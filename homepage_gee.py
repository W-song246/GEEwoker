"""National overview: owner-selected monthly MOD13A3; detailed MOD13Q1 is unchanged.

Install next to the existing Worker app.py, then call register_home_api(app,
check_token, run_gee, download_map). No credential is stored in this module.
"""
import base64
import calendar
import math
import hashlib
import json
import os
import time
from pathlib import Path
from datetime import date, datetime, timedelta
from zoneinfo import ZoneInfo

SCHEMA = 'melon-home-v1'
VISUAL_STYLE = 'approved-reference-20261130'
PRODUCTS = {'temperature': 'MODIS/061/MOD11A1', 'ndvi': 'MODIS/061/MOD13A3'}
PALETTES = {
    # Sampled from the user's approved color ramps, rather than a replacement palette.
    'temperature': ['0329ed','03b2fe','93f79e','fdcc2e','fd5f17','f6020e'],
    'ndvi': ['fae8b2','d9e867','8dd626','3cb409','017701','045001'],
}
CLASSES = {'temperature': [None,0,10,20,30,None], 'ndvi': [None,.2,.4,.6,.8,None]}
REGIONS = {
    '华东': ['31','32','33','34','35','36','37','71'],
    '华南': ['44','45','46','81','82'],
    '华中': ['41','42','43'], '华北': ['11','12','13','14','15'],
    '西南': ['50','51','52','53','54'], '西北': ['61','62','63','64','65'],
    '东北': ['21','22','23'],
}


def full_month(year, month, today=None):
    today = today or datetime.now(ZoneInfo('Asia/Shanghai')).date()
    end = date(year, month, calendar.monthrange(year, month)[1])
    return 2000 <= year <= 2026 and end < today and (year, month) != (2000, 1)


def yoy(value, previous, metric):
    if value is None or previous is None:
        return None
    if metric == 'temperature':
        return value - previous
    return (value - previous) / previous * 100 if previous > 0 else None


def period_image(year, month, metric, area):
    import ee
    import city_boundary_api as temperature
    import vegetation_explorer_api as vegetation
    first = date(year, month, 1)
    last = date(year, month, calendar.monthrange(year, month)[1])
    if metric == 'temperature':
        collection = temperature.images(first, last, area)
        band = 'LST_C'
    else:
        # Owner-approved national monthly 1 km product; reuse the same good-quality,
        # land-only mask and scaling, without fabricating per-day observations.
        collection = (ee.ImageCollection(PRODUCTS[metric]).filterDate(first.isoformat(),(last+timedelta(days=1)).isoformat())
                      .filterBounds(area).map(vegetation.prepare))
        band = 'NDVI'
    projection = ee.ImageCollection(PRODUCTS[metric]).first().select(band if metric == 'ndvi' else 'LST_Day_1km').projection()
    empty = ee.Image.constant(0).rename(band).updateMask(ee.Image.constant(0))
    # Reducers already receive their administrative geometries. Avoid a second,
    # expensive country-union mask; download_map clips the rendered image itself.
    image = ee.Image(ee.Algorithms.If(collection.size().gt(0), collection.mean(), empty)).setDefaultProjection(projection)
    return image, collection, projection


def weighted_statistics(image, area, projection, metric, classes=True):
    """Area-weighted mean and class areas on the product's native equal-area grid.

    Mask is applied before both numerator and denominator. The polygon boundary
    fraction is weighted by reduceRegion; no pixel-count percentage or seeded sample.
    """
    import ee
    pixel = ee.Image.pixelArea().updateMask(image.mask()).rename('valid_area')
    values = image.multiply(pixel).rename('weighted_sum').addBands(pixel)
    if classes:
        edges = CLASSES[metric]
        for index in range(5):
            condition = ee.Image.constant(1)
            if edges[index] is not None:
                condition = condition.And(image.gte(edges[index]))
            if edges[index+1] is not None:
                condition = condition.And(image.lt(edges[index+1]))
            values = values.addBands(pixel.updateMask(condition).rename('class_'+str(index)))
    return values.reduceRegion(reducer=ee.Reducer.sum(), geometry=area, crs=projection,
                               maxPixels=2e9, tileScale=8)


def unpack(raw, metric):
    raw = raw or {}
    area = raw.get('valid_area') or 0
    return {'mean': raw['weighted_sum']/area if area and raw.get('weighted_sum') is not None else None,
            'valid_area_m2': area,
            'classes': [{'lower': CLASSES[metric][i], 'upper': CLASSES[metric][i+1],
                         'area_m2': raw.get('class_'+str(i)) or 0,
                         'percent': (raw.get('class_'+str(i)) or 0)/area*100 if area else None}
                        for i in range(5)]}


def grouped_statistics(image,area,projection,metric,boundary):
    """One native-grid scan for national classes AND all seven regional means.

    Region membership follows rasterized administrative zones on the native grid.
    Each valid native pixel contributes its pixelArea, never its display PNG value.
    """
    import ee
    features=[]
    for feature in boundary['features']:
        prefix=str(feature.get('properties',{}).get('adcode',''))[:2]
        index=next((i for i,prefixes in enumerate(REGIONS.values()) if prefix in prefixes),None)
        if index is not None:features.append({**feature,'properties':{**feature.get('properties',{}),'zone':index}})
    zones=ee.Image.constant(-1).toInt16().setDefaultProjection(projection).paint(ee.FeatureCollection({'type':'FeatureCollection','features':features}),'zone')
    level=ee.Image.constant(0).toInt16().setDefaultProjection(projection)
    for index,edge in enumerate(CLASSES[metric][1:-1],1):level=level.where(image.gte(edge),index)
    weight=ee.Image.pixelArea().updateMask(image.mask()).updateMask(zones.gte(0))
    values=image.multiply(weight).rename('weighted_sum').addBands(weight.rename('valid_area')).addBands(zones.multiply(5).add(level).rename('zone_class'))
    return values.reduceRegion(reducer=ee.Reducer.sum().repeat(2).group(groupField=2,groupName='zone_class'),geometry=area,crs=projection,maxPixels=2e9,tileScale=8)


def unpack_grouped(raw,metric):
    total={'valid_area':0,'weighted_sum':0,**{'class_'+str(i):0 for i in range(5)}}
    zones={name:{'valid_area':0,'weighted_sum':0} for name in REGIONS}
    for group in (raw or {}).get('groups',[]):
        zone,level=divmod(int(group['zone_class']),5)
        if not 0<=zone<len(REGIONS):continue
        weighted,area=group['sum']
        if area is None or area<=0 or weighted is None:continue
        total['valid_area']+=area;total['weighted_sum']+=weighted;total['class_'+str(level)]+=area
        local=zones[list(REGIONS)[zone]];local['valid_area']+=area;local['weighted_sum']+=weighted
    return unpack(total,metric),{name:unpack(values,metric)['mean'] for name,values in zones.items()},total


def province_statistics(image,projection,metric,boundary,classes=True):
    import ee
    names=['weighted_sum','valid_area']+(['class_'+str(i) for i in range(5)] if classes else [])
    weight=ee.Image.pixelArea().updateMask(image.mask())
    values=image.multiply(weight).rename('weighted_sum').addBands(weight.rename('valid_area'))
    if classes:
        for index in range(5):
            mask=ee.Image.constant(1)
            if CLASSES[metric][index] is not None:mask=mask.And(image.gte(CLASSES[metric][index]))
            if CLASSES[metric][index+1] is not None:mask=mask.And(image.lt(CLASSES[metric][index+1]))
            values=values.addBands(weight.updateMask(mask).rename('class_'+str(index)))
    features=[f for f in boundary['features'] if any(str(f.get('properties',{}).get('adcode',''))[:2] in prefixes for prefixes in REGIONS.values())]
    rows=values.reduceRegions(collection=ee.FeatureCollection({'type':'FeatureCollection','features':features}),
                             reducer=ee.Reducer.sum().forEach(names),crs=projection,tileScale=4)
    # Return 34 short records rather than retransmitting the large GeoJSON geometry.
    # FeatureCollections nested in an EE Dictionary can be returned as collection
    # descriptions. Materialize primitive property dictionaries for annual batches.
    records=rows.toList(len(features)).map(lambda feature:ee.Dictionary({'properties':ee.Feature(feature).toDictionary(['adcode']+names)}))
    return ee.Dictionary({'features':records})


def unpack_provinces(raw,metric):
    total={'valid_area':0,'weighted_sum':0,**{'class_'+str(i):0 for i in range(5)}}
    regions={name:{'valid_area':0,'weighted_sum':0} for name in REGIONS}
    for feature in (raw or {}).get('features',[]):
        row=feature.get('properties',{})
        region=next((name for name,prefixes in REGIONS.items() if str(row.get('adcode',''))[:2] in prefixes),None)
        if region is None:continue
        for key in total:total[key]+=row.get(key) or 0
        for key in regions[region]:regions[region][key]+=row.get(key) or 0
    return unpack(total,metric),{name:unpack(row,metric)['mean'] for name,row in regions.items()}


def native_mean(raw,metric):
    return unpack_provinces(raw,metric)[0]['mean'] if raw and 'features' in raw else unpack(raw,metric)['mean']


def map_grid(boundary):
    """Same Web Mercator grid as GeoStage, from supplied real boundary coordinates.

    Avoid two extra network calls just to discover already-known bounding boxes.
    """
    points=[p for f in boundary['features'] for polygon in (f['geometry']['coordinates'] if f['geometry']['type']=='MultiPolygon' else [f['geometry']['coordinates']]) for ring in polygon for p in ring]
    west,east=min(p[0] for p in points),max(p[0] for p in points)
    south,north=min(p[1] for p in points),max(p[1] for p in points)
    radius=6378137
    left,right=[math.radians(v)*radius for v in (west,east)]
    bottom,top=[math.log(math.tan(math.pi/4+math.radians(max(-85,min(85,v)))/2))*radius for v in (south,north)]
    span_x,span_y=right-left,top-bottom
    if span_x<=0 or span_y<=0:raise ValueError('Invalid imagery bounds')
    pixel=max(span_x,span_y)/700
    width,height=max(1,min(700,math.ceil(span_x/pixel))),max(1,min(700,math.ceil(span_y/pixel)))
    grid={'dimensions':{'width':width,'height':height},'affineTransform':{'scaleX':span_x/width,'shearX':0,'translateX':left,'shearY':0,'scaleY':-span_y/height,'translateY':top},'crsCode':'EPSG:3857'}
    return [[south,west],[north,east]],grid


def national_history_plan(today=None):
    today=today or datetime.now(ZoneInfo('Asia/Shanghai')).date()
    years=[2025]+[year for year in range(min(2026,today.year),2014,-1) if year!=2025]
    for year in years:
        months=sorted((m for m in range(1,13) if full_month(year,m,today)),key=lambda m:abs(m-7) if year==2025 else -m)
        for month in months:
            for operation,metric in [('map','temperature'),('map','ndvi'),('monthly','temperature')]:
                yield operation,year,month,metric
        if months:yield 'annual',year,7,'temperature'


def cached_month_means(payload,year,month):
    """Annual charts reuse already computed native monthly means exactly."""
    path=worker_cache_path({**payload,'operation':'monthly','year':year,'month':month,'metric':'temperature'})
    try:
        saved=json.loads(path.read_text(encoding='utf-8'));data=saved['data']
        if (saved['expires']<=time.time() or data.get('source_mode')!='live' or data.get('datasets')!=PRODUCTS
            or data.get('year')!=year or data.get('month')!=month):return {}
        result={}
        for metric in PRODUCTS:
            if metric not in data.get('statistics',{}):continue
            value=data['statistics'][metric].get('mean')
            if value is None or (isinstance(value,(int,float)) and math.isfinite(value)):result[metric]=value
        return result
    except (OSError,KeyError,ValueError,TypeError):return {}


def calculate(payload, download_map, run_chunk=None, progress=None):
    import ee
    year, month, operation = payload['year'], payload.get('month', 7), payload['operation']
    collection = ee.FeatureCollection(payload['boundary'])
    bounds,_=map_grid(payload['boundary'])
    area=ee.Geometry.Rectangle([bounds[0][1],bounds[0][0],bounds[1][1],bounds[1][0]],geodesic=False)
    result = {'schema': SCHEMA, 'operation': operation, 'year': year, 'month': month,
              'code': payload.get('code','100000'), 'metric': payload.get('metric','temperature'),
              'source_mode': 'live', 'datasets': PRODUCTS,
              'visual_style': VISUAL_STYLE,
              'method': 'QC-filtered monthly pixel-mean composites; native-grid pixel-area weighted; class percentages use valid area',
              'ndvi_time_basis': 'MOD13A3_monthly_product_weighted_temporal_average',
              'scope': 'national' if operation != 'map' else payload.get('code','100000')}
    if operation == 'annual':
        raw = {};known={}
        def value_for(year,month,metric):
            key=f'{year}-{month}-{metric}'
            return known[key] if key in known else native_mean(raw.get(key),metric)
        # Bound each GEE computation to at most four national reductions.
        # A single 48-reduction graph can exceed the interactive aggregation quota.
        for m in range(1,13):
            graphs = {}
            for comparison_year in (year-1, year):
                if not full_month(comparison_year,m):
                    continue
                monthly=cached_month_means(payload,comparison_year,m)
                for metric in PRODUCTS:
                    if metric in monthly:
                        known[f'{comparison_year}-{m}-{metric}']=monthly[metric]
                        continue
                    image, _, projection = period_image(comparison_year,m,metric,area)
                    graphs[f'{comparison_year}-{m}-{metric}'] = province_statistics(image,projection,metric,payload['boundary'],False)
            if graphs:
                def compute():return ee.Dictionary(graphs).getInfo()
                if run_chunk:
                    # Completed months survive a retry; never redo the entire year.
                    piece=worker_cache_path({**payload,'annual_piece':m})
                    saved=None
                    try:
                        doc=json.loads(piece.read_text(encoding='utf-8'))
                        if doc['expires']>time.time():saved=doc['data']
                    except (OSError,ValueError,KeyError):pass
                    if saved is None:
                        saved=run_chunk(compute)
                        temporary=piece.with_suffix('.tmp')
                        temporary.write_text(json.dumps({'expires':time.time()+cache_seconds(payload),'data':saved},allow_nan=False),encoding='utf-8')
                        os.replace(temporary,piece)
                    raw.update(saved)
                else:raw.update(compute())
            if progress:
                rows=[]
                for completed in range(1,13):
                    row={'month':completed}
                    for metric in PRODUCTS:
                        value=value_for(year,completed,metric)
                        previous=value_for(year-1,completed,metric)
                        row[metric]=value
                        row[metric+'_yoy']=yoy(value,previous,metric)
                    rows.append(row)
                progress({**result,'status':'partial','months':rows,'completed_months':m})
        result['months'] = []
        for m in range(1,13):
            row = {'month':m}
            for metric in PRODUCTS:
                value = value_for(year,m,metric)
                previous = value_for(year-1,m,metric)
                row[metric] = value
                row[metric+'_yoy'] = yoy(value,previous,metric)
            result['months'].append(row)
        return result
    if not full_month(year,month):
        return {**result, 'status':'unavailable','message':'该月份尚未完成或没有对应产品，暂无数据。'}
    if operation == 'map':
        metric = payload['metric']
        image, images, projection = period_image(year,month,metric,area)
        def count():return images.size().getInfo()
        available = run_chunk(count) if run_chunk else count()
        if not available:
            return {**result,'status':'unavailable','message':'该范围暂无通过质量筛选的影像。'}
        result['bounds'],grid=map_grid(payload['boundary'])
        def download():
            visual=image.clipToCollection(collection).visualize(min=-20 if metric=='temperature' else -.2,max=50 if metric=='temperature' else 1,palette=PALETTES[metric],forceRgbOutput=True)
            content=ee.data.computePixels({'expression':visual,'fileFormat':'PNG','grid':grid})
            if len(content)>4*1024*1024 or not content.startswith(b'\x89PNG\r\n\x1a\n'):raise ValueError('Invalid imagery PNG')
            return base64.b64encode(content).decode('ascii')
        result['map_png_base64'] = run_chunk(download) if run_chunk else download()
        return result
    if run_chunk:
        result['statistics']={};regional={name:{'name':name} for name in REGIONS}
        for metric in PRODUCTS:
            image,_,projection=period_image(year,month,metric,area)
            raw=run_chunk(lambda:province_statistics(image,projection,metric,payload['boundary']).getInfo())
            statistics,means=unpack_provinces(raw,metric)
            result['statistics'][metric]=statistics
            for name,value in means.items():regional[name][metric]=value
            if progress:progress({**result,'status':'partial','regions':list(regional.values()),'completed_metrics':list(result['statistics'])})
        result['regions']=list(regional.values())
        result['metric_status']={m:('ready' if result['statistics'][m]['mean'] is not None else 'unavailable') for m in PRODUCTS}
        result['regions_note']='七大区域按省级行政区归并，台湾省归入华东。首页NDVI使用MOD13A3月度1公里产品，温度使用MOD11A1；均在产品原生网格按省界计算有效像元面积及加权和后汇总。详细查询保留MOD13Q1原生250米。'
        return result
    graphs = {}
    for metric in PRODUCTS:
        image, _, projection = period_image(year,month,metric,area)
        graphs[metric] = weighted_statistics(image,area,projection,metric)
        for name, prefixes in REGIONS.items():
            features = [f for f in payload['boundary']['features'] if str(f['properties'].get('adcode',''))[:2] in prefixes]
            if features:
                region = ee.FeatureCollection({'type':'FeatureCollection','features':features}).geometry(maxError=100)
                graphs[name+'-'+metric] = weighted_statistics(image,region,projection,metric,False)
    if run_chunk:
        raw={}
        # Limit simultaneous aggregations without changing the native scientific grid.
        keys=list(graphs)
        for offset in range(0,len(keys),3):
            part={k:graphs[k] for k in keys[offset:offset+3]}
            raw.update(run_chunk(lambda:ee.Dictionary(part).getInfo()))
    else:raw = ee.Dictionary(graphs).getInfo()
    result['statistics'] = {metric:unpack(raw.get(metric),metric) for metric in PRODUCTS}
    result['regions'] = [{'name':name,**{metric:unpack(raw.get(name+'-'+metric),metric)['mean'] for metric in PRODUCTS}} for name in REGIONS]
    result['regions_note'] = '七大区域按省级行政区归并，台湾省归入华东。面积占比分母为各产品有效像元面积。'
    return result


def worker_cache_path(payload):
    identity={k:v for k,v in payload.items()}
    identity['schema']=SCHEMA;identity['visual_style']=VISUAL_STYLE;identity['datasets']=PRODUCTS
    if payload['operation']!='map':identity['statistics_revision']='native-province-values-v2'
    digest=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    root=Path(os.getenv('MELON_HOME_CACHE_DIR','/tmp/melon-home-cache'))
    root.mkdir(parents=True,exist_ok=True)
    return root/(digest+'.json')


def cache_seconds(payload,historical=90*86400):
    today=datetime.now(ZoneInfo('Asia/Shanghai')).date()
    if payload['operation']=='annual':
        return 6*3600 if payload['year']>=today.year else historical
    last=date(payload['year'],payload['month'],calendar.monthrange(payload['year'],payload['month'])[1])
    return 6*3600 if (today-last).days<=62 else historical


def cached_calculate(payload,download_map,run_chunk=None,progress=None):
    path=worker_cache_path(payload)
    if path.is_file():
        try:
            record=json.loads(path.read_text(encoding='utf-8'))
            if record['expires']>time.time():return record['data']
        except (OSError,ValueError,KeyError):pass
    began=time.monotonic()
    result=calculate(payload,download_map,run_chunk,progress)
    result['gee_generated_at']=datetime.now(ZoneInfo('Asia/Shanghai')).isoformat()
    result['gee_calculation_seconds']=round(time.monotonic()-began,3)
    if result.get('status')!='unavailable':
        temporary=path.with_suffix('.'+os.urandom(5).hex()+'.tmp')
        temporary.write_text(json.dumps({'expires':time.time()+cache_seconds(payload),'data':result},allow_nan=False),encoding='utf-8')
        os.replace(temporary,path)
    return result


def register_home_api(app, check_token, run_gee, download_map):
    # Existing region/point endpoints reference these modules at call time.
    # Keep scientific calculations unchanged; align ONLY their PNG visualization.
    import city_boundary_api
    import vegetation_explorer_api
    import temperature_explorer_api
    city_boundary_api.PALETTE = PALETTES['temperature']
    vegetation_explorer_api.PALETTE = PALETTES['ndvi']
    def mark_metadata(module):
        original=module.metadata
        if getattr(original,'_approved_style23',False):return
        def metadata(*args,**kwargs):
            return {**original(*args,**kwargs),'visual_style':VISUAL_STYLE}
        metadata._approved_style23=True
        module.metadata=metadata
    mark_metadata(temperature_explorer_api)
    mark_metadata(vegetation_explorer_api)
    from fastapi import Depends, HTTPException, Header
    from pydantic import BaseModel, ConfigDict, Field
    from typing import Literal
    @app.get('/research2/home/capabilities',dependencies=[Depends(check_token)])
    def capabilities():
        return {'schema':SCHEMA,'visual_style':VISUAL_STYLE,'datasets':PRODUCTS,'precompute':True,'statistics_revision':2}
    class OverviewQuery(BaseModel):
        model_config = ConfigDict(extra='forbid')
        year: int = Field(ge=2000,le=2026)
        month: int = Field(default=7,ge=1,le=12)
        operation: Literal['monthly','annual','map']
        metric: Literal['temperature','ndvi'] = 'temperature'
        code: str = Field(default='100000',pattern=r'^\d{6}$')
        boundary: dict | None = None
    from home_jobs import HomeJobs
    service=HomeJobs(run_gee,download_map)
    app.state.home_jobs=service
    @app.post('/research2/home/overview',dependencies=[Depends(check_token)])
    def overview(query:OverviewQuery,x_melon_priority:str=Header(default='foreground')):
        boundary = query.boundary
        if boundary is None and query.code=='100000':
            boundary=service.national(query.operation,query.year,query.month,query.metric)['boundary']
        if not isinstance(boundary,dict):raise HTTPException(422,'Administrative boundary required')
        if boundary.get('type') != 'FeatureCollection' or not 1 <= len(boundary.get('features',[])) <= 500:
            raise HTTPException(422,'Invalid administrative FeatureCollection')
        # Cache hits do not need to enter the single active GEE computation slot.
        payload={**query.model_dump(),'boundary':boundary};path=worker_cache_path(payload)
        if path.is_file():
            try:
                saved=json.loads(path.read_text(encoding='utf-8'))
                if saved['expires']>time.time():return saved['data']
            except (OSError,ValueError,KeyError):pass
        return service.get(payload,priority=30 if x_melon_priority=='background' else None)
    @app.get('/research2/home/snapshot')
    def snapshot(operation:str='monthly',year:int=2025,month:int=7,metric:str='temperature'):
        # Only already-precomputed public NATIONAL observations; never starts GEE work.
        if operation not in ('map','monthly','annual') or not 2000<=year<=2026 or not 1<=month<=12 or metric not in PRODUCTS:
            raise HTTPException(422,'Invalid period or operation')
        return service.snapshot(operation,year,month,metric)
    from contextlib import asynccontextmanager
    previous=app.router.lifespan_context
    @asynccontextmanager
    async def lifespan(application):
        async with previous(application):
            service.start_default()
            yield
            service.stop.set()
    app.router.lifespan_context=lifespan


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Precompute real national homepage data in the existing GEE Worker environment.')
    parser.add_argument('--precompute',action='store_true',required=True)
    parser.add_argument('--year',type=int,default=2025)
    parser.add_argument('--month',type=int,default=7)
    parser.add_argument('--boundary',type=Path,default=Path(__file__).resolve().parent/'home_national_boundaries.json')
    args=parser.parse_args()
    if not 2000<=args.year<=2026 or not 1<=args.month<=12:parser.error('Invalid year/month')
    import app as worker
    worker.initialize_gee()
    boundary=json.loads(args.boundary.read_text(encoding='utf-8'))
    for operation,metric in [('map','temperature'),('map','ndvi'),('monthly','temperature'),('annual','temperature')]:
        payload={'operation':operation,'year':args.year,'month':7 if operation=='annual' else args.month,'code':'100000','metric':metric,'boundary':boundary}
        result=cached_calculate(payload,worker.download_map,worker.run_gee)
        print(operation,metric,result.get('status','ready'),flush=True)
