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
VISUAL_STYLE = 'approved-reference-20261130|official-tdt-national-20261202'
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


CANONICAL_CATALOG27='c-pPK*-mTQwk7y0SNAy{mS<s`{FTss2t|aHDP=}V`I-s|0|pGHuCb}>wH9D%u)+KcuKpr>pEm34(Rv%6Ua8R8+Pe3gHqD%)>_zLX|L6br-~a3X{onrkzyELl_V1a@zyGIy`}hCxU;eM;|7(@EzUseQuM_%T{@4Hg|M)-u+yC?5|A+h!|M{N}{BR$6o#-|<Tjl!jN8E?LUaPHxMSbXh{-=KfVDL|1_w3UPjQ<I2SND3`4;+|v|8%XjRO7(hKY^WthxX2G>+X(Y^Uhy?dTGCmbKuxNfxWHE*6CyW{(xfL$!O1h`u=*x8KmC$ZtG>A149RRRR4M_abV>9>FsjsjgMx=8TQucMXUJ8fzGhE$H&_T>m29|yZqg5?S%uKF>l>Yf7Mqw&>8bq<GEFzPJsU*|8c;9`!QGT$Ft$9KluCAAK>b5t@6<gaP_zEA9SZsU<g3nDHP~TY-?ew^*+vlG5n$&1{~;2Y^Q$QK02eo%n#V}U#}k=n1Mat+gs&8cX(v77Wg~5>t4R3+pKY*yY8>g+pk3qbl3gOUTd$xf$q9*T<YPl>G|vK(!VJr!_I)t((mo<$d7WMv-G=b2j3@yS^A-!?oPEZWF3d@DwgxHbt5}#YWRi;aZ&d+K3g~B5DIav%Ce%1Iy7rlMt5P61Dyf>s&DjmN}U7Gk2+)AJ=yU7s5{161$sq=xB+@^pX~?!;c)ODHhsSsWbF5}7C#Blo!;w{*3B*lIz!n#D!0~`Indqqg{Ri-CkHxX-ut!Pn^@sM_YQrzYd?H&pgZ7C`<>kx3JjeAZ*Lv8_X`}DfjdWUS_*V;h~i|sw#0#<`;Jc(mE&7T21yoidv3g4z5S|Re7)}KDZR8p*FY}d+pzhwvv}JoZ?;~}T9s@1Xx=?&o0VQ=TDPwSy31#0UXKw9j9@2zy)7p|JZ;=VKo^;ec*@BUfHC-TOV4`+h6pTsfbMm;blRGJ=0Nwnm+4?vwgPi#Ui#iK55V^GIR`q+y<K^0olkbwUnw?l$G>r|f1Rwnz}@FEOJDVC4s^b!`&rOKm;#;G>@1c#>op2=7yZDpNESeM?p%!VPGhP4wCG>)L5{DT_Fbuc|IxWQ>MT$5=R*73-)yxY7x~^?FZI{k)HioGTu%;7*`H(|1@4BEQP(??0?mXEcBa{I&M$T@&h^l|ucYlc*r@&QWZwpVpg$(9;seJ<V2`zDAE~XQSl57>+ZDTr0^Q3{Y{p)5r`<SeZ!L9aezxx$Y%zvG0FF+tvB-g7I3LTeQy`q_{}|~0^60NM{~`%td4CVix6x=O)_Jks#BFc#HEmWSu)!v{W2?Z>J*6ttTUMYuKBo)R5mcZvpRI?Q{Nu5~BKI)uPMm$c9dV#*JJeoVZ~U(Z@I8<1_XjqO5uBv6%en(8(0IVh3moV!<Y&*%xlxA`YOqAEWz(Cu<0yAWydHThstC-Qw@<y@D9{ZcoKN?5o;lE6mDfug<r?ml`_{@O1-hH6zsN`1PLX@+5BA6OxLl0X4U;F_Q(BzB@59$@z1aQfW8EAnTQA0l)>LougS|!!TkrG83v}=DMnk8W0<-A+OXz_C-BVF^i8>%;USfAUwWf<-uiG5xZl{AK-N_W_j_K}nt9HSGd32V=ETup<{PS`to)-mzyC7!4{R0PPaJ$@WaUkrg2j5q_`>J(W;3#(xUyI%sjA8yfMqA8mvHm(vvt?p;m*`@;`Nd3>I1fRr9sM(OJGqhB&pmZgQ?^sq-A<if`<;t%_P$y7*Sm}N?Ylz`%(*7jk;nVa!lm<C?9Q)npt}N_%k3JyowDGjKkqA$%v;voPQC4_=fKXomyQl-(esNrG>$1MkIwwI=kL0oeDmfxL9(#v<df_CPrIA0U9ISGNP+IAyD8~8Pl4`eZ?ADw1b3A0lif|%Jv`#5EQH{FGZ(rOvas8m@r<B5CzUCRa(8-vbN!9;lXcC~{tt9^J|uae<9o1ZpMZPx`O_0M$mRoFq&{E>Q`@S1a9{-Mv~#@Ds&DaQ#~tYRLk*xTour*SIq-~*&S-F6f#GOz%p3$6Zcfxaq(I1F&3EVSJVBlu#u;W>#Y+x!x9sCg=k%QdUF$#xtW2-J99ReS7hN?J2#)oK=Mcz&v0dBM1QrFlr~UdaN4c>{-Pi{ln1}3@#~aAOaVBZ5y)zEP&Ec_1a_(`~eLD4=q&ato|5?Xr7kMrh_||{x_CV7B-iS&LA}arU^l0CG)a*KUL`$Eo=1ba^%R|&~sZ4WC3Jek0IOjn3pm?jbOY`03v)1*p$0yCZVTQqrlljQQHYq-;F-w6ahQqIfytR$xe4s#+;}-KcB@~he3*hEM7Fzm4t`%N+Y*p)nhgNqao;v*L92v{Mxs>vG4BTr<g&y*55cU3IaK#K;Zewu5d-F<T5O4lm_5`!WVDa2j*JjLJIhy^Xs1P|6#S#Zb5W@4=fMf3Z>Qt6JX^=5ET_+|rCP#r_#B6nTZ#d9hN6U}8vnkLGGne_#xyNwp`k=kH(yHtaU5#VR8S1Z;v@>)p7ue<XHw$?z7up|azn=P%#qtDLR}XW-Bw@DDm}^~0ctCx03UnhSjj7(xA_rm|ytnm8cb%K@Y&GUudvhtfF7xAuvEP5Qpq~IkaKkC(M}Tk=SL*!s7GMZrL{0xwpnGkc?{H6CfF?RfZ*Kv*(ZS6b?>px47Z)c|mbT=*Gj<|Iil0du+zq`|U%7EEKnNO@e11OgJC2Uj%S~AoNQF6?<X(9Os4yDoV`L}+!dbk3(t5A6!OK97;QE|rurnshe(wE6cln$>bDuH;>3CfdZyun#d^U=nbq48prL<909^(t1pJQice@6e}_{%^NyZ-~qm3iCb$Dc4@0$>aLEAa*EErPt1cwfVrEfMguPJgOfFm!=NNJ41|FQ85mzY!9qx}S?QTpJ-<rM<VLUf%sR$GWFNZL_;jYVG~x*fH=3B^=w{=P&D?;1Xh0&x`?KH_5r#Brco+1Ms;t>`#FZ6P@Zzo>L$kZpjRHKYq9N=R1w}*79t7{jIlm)j6$q%aioo!HQfu{i>g`lMB*jNv@}ywlIPWT9Ms_6ZRSbu+(Iyvm;J{kxTnoX-&^^V2nU^777q@r`r#*d)ZhA0a7G;8#5e;m$OoYC@=yd5ltaPNLgq<t<WHW0^OMB%ej6y1G0tFpHyS;nUxUYD(*WT!&U;4Uij={rk=T>f^sj>-sBub1%}wfcwZ6b!8?_S1ZBQD0_vXH8!2B6L)HG+_bfvA^{>~tR&kdD-J|yIwzILrfm!_1e9R#&EJ?YRm;+>-Fx&g~pb=aObmP3jDquHggbCl)$+MCsC@_z_$?Ihf90N0iW}PC;BDe1g90gZ=;d|ei)e$30Og=efb;Kj>i8wItz!D=7W-isN;=>LJ$==RW>t&Av-LI0nT9z*Zf}t!2=-UIoMch?cT~CcgM40E&hxkxs(JOlB-4`e@z|*g{O~*6~XMTO1qaft=AQUhPWT$R_5Qe+ik;y2GkAF1^e2Bryo&S2hP8(tj=$}th$1}o!zSxJfL_vVCY|p1Vr%g5{7*c;ZZ|_ZVU<joHp7RGo>f7to#fVHu{r1xfbeSn<1&+$&@++Ki;27NdN?m0@chbKa^Iz{PeA4p}g&X1gfsnGqyu{~Va|v-@$*Ff()+55Wub9_r?@^#@Lu@r#n^g{UO{B{g8kdVOKrE(ar%~ZRm%Z&nxmVNviN{pODDdeLM~&gq*qNq4_g?DG-FOah2>)ul=4sK!CKQN;G=s_>yN29%{A`SHHbb0PAF5Z`8iMez*kWpFkPm|h@RuC9OEnI3gTRdwj&c{!TcP!^!+|l9YOc>YFbfqZO7x~cI5qZ_c0qx8{N&q94s@sJ{<w8dZQ3z3Z+xESSZH$NETyABccKeR9$O7U$%FZm8}?*TBQDDe-ATScz!R0QgU5!zVyegXT{C5!n#gMHf-=ek2=`XyzJ1TGBaEzeKHvFH#mK5GdwpLDbnmUlpY6we4vdkyPf=M6CNm180$q#Y>4u-NCjPoy;wU%9A_h3ikO&Ym72<vRfUbGDTjQtziLgTPqd<2;R_{5=osGLDC6YxLCH`vO_O5=DlNh7Kz3PI8upU7v^72OexRAEOAxhjiZ>Uj0Ryc;MHfOj)fx%x54Dl6?;i{tN=OScQQj~j-OX>0c76)drM)~ZW1Kq2fo|qW+ZEwDLHUX4iiE+)1#tf8T>F_O`P#~Oq*L%wBAPWcszjsaj(=_lK12?swksf48hSuoD5CL9!mu=L3y6TkPhA+X`)a)kQD7yq>tl8BRPHlw)BdDyQb%Qa6pu10%&c_A?f*n#l=ry+W+r;nK+9GiGlS<pI;=KOb%wue#wlZw{TkXU5R&AZb4W+gANONg1)+VZD!d&(kOXB`Hd!C#ZE*!Wh%f&%%b=bs1b(-YkDG4CP>a_Ouv|PhqjTMfKkP5&GHDWAK)01F+nFHM;W9LJnqrIsKAsEt7V{A&=-uBckVL;!qT6$p1DllnTdWggrOYSzCvYKRRcgqv)?M1oMyM=WP^RvGJ!G>feJD217Zo~3ZW<j`S_FGw56e$bBmQJ<iC);mLHgpj5RV*tTjIne|-b9CkzH)@Tv4>jPD?@@qiupau4T8E-2&*OVKCHXP_nJN+W+6T$bk(_7k=fRWADP|=<0g-KQSws^V!Q(^Uz%9`v%f{{p4h~Li}PQNart+**yO+KZobb#r&N(0!m+NQxjEhvE5$bsK({VXD<w7|-;GVJn$%x3%O?g+k#6%NZTY~t`Dg0bWJ5^zU)Yy(aU;Z{VBZPhU3jRqyvQE{mg0DiMY>~*3AgHNU+?Gq7u{Jun{8L#InWLDmKJqI^ZABajQ)s^!qJFL=()NeE4DXz-I`xzrZv<7>ESQ8^XYDT^EPdUv*wbco@{Kw(DfJDaJn}bHh?<xW_!Nm86^xx&rJ7?3yuxpJNu?ftF*x35ruQCYm4k%_twujFbn5(>*k09-COp3t~axyGx=EI`!feNj;z)0<DSlB${glwN$-3~pCeO)-1X98_o>vqt^45S1ee$+`&tNicNc%P<|;DrowakF{>`IgN(YQ4{sTC-x>vW)hCN}X_w_27-l2cSJqCAXWf{x6b$1pyJd4KvH{5e8K~&v&g5OOL4_C77<9%<YY@H>=y60tSM?P3xVv5D7ZWSeFb<45tSRN<qZt1jB_x!ZGTMpkm)UX(6EHV@y=k1rx5mt2`Po_tY`Hg{mO=lgj>i`1zos&oEyT%yESL-l2zdYv*g!BKvJ$GInr5e6}o!@p4+V7uC-&ix;V|X~plnd$qbuw+ZA?B^ZAvg4%$C&rRTK8#+jUvRnmD<jturbEGTN~4~5-i5Bw}xa`Ff2A<@0pUve1fpI4%OOhvh*L+{^0YCBxv^`&#WUM8vYWWdkl?NDq6>|NN+F*HA{_vGI`jZG<6K(adj#O!<I(?x@i5C^{)Vm`3ta`wm<b#`-(6I>oXjO%s~+N496jJ5P;v=zx=pe5+IG~XF-EBge8Fm&g(~iY_+sOg{ah5z1;oW_YW#q<Nd!h1Rj_<kmGloEwlhk>hAnftM={<AO&Dp{|ioUxB!MomEzvYou$Lh)in2i0<g2iSxbK+2RZz&#&qkp&auF}c@}Ow2LkivM6g;T$*|ywU7vK<_BasOsJmk6ki#he2V!thR5t$<Vafl|x>)~u-zAH34CY=<!p*6)6**??z5a8abuea@*Z|Jg0UY#VWr!~%CI-bqpyxZ<`{!?@gnQfpL5Ji+F1Mka;Q%xp+xN4Bu=LPJAkN5zAQK>zhs-kLCINyB%LOY+4UAr@YSdh;aG>ift`%7IYGC9_b(2dm;N309f(x?3!d-z;ER_$}njAt24~%H(SA9{kha4Eg^eQ`u0Zjobqu(b$H(vCxA;AL*1mj&+WQ~zof{dXW%UPeco=gb(nnl_YV2HB1_gfqo5%Gql6N+^gKxchh1PPU+NU`n$*eWWI$@jbNF)%|}%n8ta*_|6TXY2gK0z+kedSNpLnqA_csu1s>l-yupy-aaGCxHFj+h0hNztczHK3^+%_BI5Q{aY4-$(>*Gp7jE3<JQ8Y4+z%2upUSmQv!5{>i$>j{%UBosXhd|M`o<g@Ur6@foPa6uaxnPOy*9-#>ht+QLL(X;2ao%W`$O8Fd(qG<z-3IP=S!Q?td5=Du|5hk$KZh8(#>KC&h0E<{>lIpuGLNUH_Rj)|g@ID{hhxhRlonG~?$bKp;FWdVev7n$+&xZwiF5PChJc2*HYOAFT;RHGK%7Ui(dVcFGV!D0Yy7A>RR^*mn7rNwX!u2!TYISApPI-+YK3W!lJO(c!GBk{~%nQ4VD0)Vs@F`G)oLG_syPf*Jy+t)q4Jk;w9$DSK?LT*j1(5m_w-VoksbqgNzA$hguY6as<zg8ihV1)`!Lcl86*JQf{<6de?O1QnQe#0O`epSMPb=tNMUdpF+~dw1`x>MX^A)j3}1Hs2@^?(xbdt7A=oXnAQe{pgGj82C+9J!n$~Y|Q3`xjh520`k);^hbdau0ZZbjKNu*D2Qnj0)_>1t}*Rd|HcW_K}b`7NS<>C`lI$uHpNkP$&O;Lr~6h&b`&q1?{h38*UIba2?xTdxAgUXz=0qZyr#uE_tz9_50C3*KF~<Z9E^h<S!CmN3b*?0Z2iI<SGM&KO&QsYQDIRtkJ|aB8oMuovQ*<(^j+JJ?-Yo|YTMuEsQEm!m~|FXJ`ZD&YtMXpX3#h4%keQFY>@tIka<I*i-fUWYaD3$b5xoX2om45$yV`+1y&PmfEw5RvS&N2A?dY}GOVFpHGDs!_aZX8)E3T!XrJwQwgVJ5wi<Qr#%ECE_nUIjrx&CjX&G=(Q~~Mil8tqUHcnZK>gZUzq0^OLDw3U|+pJH4%%}tps5xvZSw%DX^_By%b%=f&144klai)O?GFp+D7hT8<2*X-@{Fg-t;}rloTSDH$19y<A&_KZU@TM<;Y0RR*E24BAn8qx9Q6&zHM(AG@n8qxU1n3pkI1p-lKAA#XVA`n2&h-81Oo&84c9I837;Q~gX%ry9(*6G6kHC3J9u3I6&B#NuBP&lNKNH%Y`MV#8><_f>KDr<0BYsHUlpP+f*fS%*E)0?#ZBHI@AmlxNf4w#aH=o%rKgf<rTmJBns-{oSZwu_<@^Q_9?lCv}rp^ZgW-x830<8=fU~L#H)leX04*F-tuu9bAAu?=#vuv;#LGlB7PF6nDg_t{R?H%<_B<WkAPs6odIrt7V8X$xt&b4y{1-hok?5f62DbS4>o-BX!NzBR$F&X{#khZdHjFW~g0}|t;!O*}c{2yQH_9E*5B9cnL8s8lr)R2ercy<nGl6EvAu-yk2{;<(NnSL>a*d-odL{i6$MQ#F&A0|z>YV5<Jz!3eKAI!!M3{iB@(_+|%#g;3-U1sl##Ovg?Yu_DEY>**uLcR^N*Ub{^l9B);tivIt2?~V3^l@>JCLtRL^sp1=Oo=ZUWa_6T2?C=NASx+*w6YKixI19VJ_<A;XJv4cLCB(P;b!Y*h6C}=)f~B4JonY1o6STJANAYl$mNi6o+99+kD%^c!839|a+GM7(l@jsK{AuKsa`^W<i|m9fC9nbYI^Lb9J|B%pPhD-A)T=F{PnTJ2Q`n&F{Qj-AA#lgc*8m|DG)aA#*A=n*rx(3PtWM{X$qwGdh*t3V}f<%^41GmY%kkbp>HpPXW4j`FeNVem;GU58K5kg^s!tnk+%v^rmE8XYW(Iv*OA{iXZ?s0pnK^r-4C233yk5$(i|`aW>LtZxkG_)2H*W;nv4lBYsA5ugBuHG19UD|)Goa{815%RyTd*kPbBJw?*QBGu&}0FU9;#y<0{IEV>x-#7g626(@hRUEe=gxQ{Wh$mu3E^p@rf3jtY8Gpedj%);Q3x&X|K7njW4KKk@+K&}{DMpEe67G^CBqH|>i^fuM@e<fyFWE_0xJJ5?{eFPO)pj+q~(Bch%Rq#0vi8u^KSdh3%MY^IT)lB8c>*};Ye`^U2UGoY%b?2N!zw?Z#rGm4&s#P1dsIWPjJptnBHfv)khJ)!^9e{w8ve#?V$iGw<ayMh<TO%07Rv)%Ln6thvz2DKsnQ364qgUd2GzSw*Rb}ujk!Zr?ks4?C8z%&jNk`J|=P2)frHf^Cwfn!iYN3)^=1gQk6wR^2{pnHAKSHHQq2n09!=EcL;L2vW*sGq$Yy1sF1ydJft57~5L@n>PxvtEF&({4P{*q;Jp;`CBr7UkDG=_kdy>GpcV_nHCr9rH{Sgv+(4W}hBM=w{zef9EjFM1h|Fsa~Qf6NUED@(K-rnr?X7S#`R~fu_wiA1ahGOvv>dm_@aB-!JCy7d=48CNA%>HXaEufOx)|JtPzWt4;&SeFkF6_#+vpw&{6ghz5w)M1wx2C7Q&ZRLf$i#<5v!<?Z?Fu&gW7-N#clU|2D+G~cbwaUf&|_NZ-Z+NX(N^tUBorXY(BNqstP{2^x0UB1-ot<q$JkhR%4;pb4G8}Pch>P{Xdop>2G#<Fv6`eyCtEmLC}OG+nZm}+AJ3;@VfWdqxrOMFR*q*5T1yH{m2zus@9-XS$MVEQ!mC-5(%3IaH#C5)Mx&yq(n_)w=wEv%f|d0wk5J`Xu?4E8|l?1KVfvuu~T3%}UNKrp0zCj(jMzz9<W`&%4{;{2VPWsmUz+^xhrTc^M{18ij`t*yYkVFk=p_?_mC`NxB}3~9C6fo+20z1DzlB>}DOXN3c?Fh>N<C@@`}I4~V@Bst-+C9$UQh$_DXrX7u}5mwt7*v2u-<?m3U0fOaG9x!AqFoZB^_p{2U6SR{i<zgDxox`S+bfaN3PScG>TP5%d4QONC@|55B!!pkK$=2)@y@A{iL8m0f-`ikthkPFLwe(`AmJsr_RC;@RkptbJ)$AP;SW1BLDA^O!%_GqdVG#pEz-pWc$C#$*6pPX?+z1w6gd!iLDR=^OuTv?4JGtXPV^rQ0=$eK7+*nCputtn+_D(Y`WLP0$(;J^tCy)#)L~L5uJJKkK0u2wxGgOd#*EmN~X`>>Q6z(3WzpgwPh%kdTb81#BMCO@RI?<~G31w1O&^lXW<A4%N#TwJGNq`~hOi4=t3IvUmX&zC?pj^KclGYwMFpKWR$sGm4q>AoSv&m)&lHOv|4e0b1h+9ufE7^2nwdlpbQ<J<+wKh~sPM?L^!1qIb6a<)AT6ym*R>)8UXfz$I^T=S3%eucfcPMfxI&5b%WMK(Bz(6pgttt?y$$Y5_FhZS@L9HD|<w1n?buLX}D}<U$0e735LnlKY0lt@1@;=$tfT1m=l&-yZGaMLWI*&*pgtnA&Z-?D82@vGVZ+bi99606%P~KP#odThc%ig8$t05l0_0&Bob6_}v+Z>v*Ofm4a2L%N}gO79N1&~_L1e?X0K;K`-R4~ixCcr$LfW8q5+%V)>Ny7jP=z0RuQ1#nTF-spLEf1u4c4#&#1lFS1&0qE3!*`2eEp`^ClyGm}+>jAF7ox#(!+|kG=6e%$4s_@1eNBZ*888DSe&=*W8!}@1aI;t4=Rh}hQn}P3JQ52^ut<uaTRFh>*D79%03ipu>#u&ndVeQCY^~jXc_0pch~&GiLs51}n|fsF$P;Y81eonmhM@-t6O}aU;y`zzjteZ&k^m!gaF*#%fgvEXq@649J`D}~t#wn?Yun!MA!eAQbyZ3wS!lUx-ZdQ}iAfXA9OybCk8)Vip#pnc(;Ix2LaczO`hZ9bvl+?IlIiX%9OWJ#d&f-ET7eMkN``#|)~r5i3+eAC*cyP;L2u%L3r>fSJk)$=`Wi4D!LB?92DVOGJ@70RC<RXLzby{LwuCHdlK@Tq{2m9wnAR`;C9Mq57^NQ4hYDiylI+n&U*t6~Aiw;`<QWp6n`*7RGD<)KbcqlbEBeY5IEHO#nYAFmT$YT$%bA8|EBs}_dwG5BOdqfX8|O(sZdNLrU{Ok#)%GO7*vQ?i@u|f)r}8LMrZ$^FP8KVfN`N7lL>kDWK<rt}suV-RC2XBfuw0`8a~b<#qn$Nb3>Mxpe=-3E@G_m<c@B)R1eEf|LSPd}WI}F_!D1LTBRT9yt<SM<%fWrmi%}Dx`zB8(%DZDg!yIPH8lhn~b_!+Ir!N6Qi@-9A6NiQd`De67QvD8*jUguQO(|`lA;>;>hztt^*#)RZ3j@NrE@g$n&3!uO*buvAkY1t+gb4cc0gJ{c&?Q-PDtDdg4hNb%$J-_aLW|gBghri_F>FYlLOIn(Adp<Y_86uRCzoGm?NAb+6;-0{0|v?07CfU2rO#?S^F4wRSld;PDTP{xwJBB%nE=sc^UND4YV`+yv;)&<3s%+NV#gbVB}%{34GGi6M*4nB_dfd?CQ~r6#cy-<>CvH}D*@ZsXwZXn!wUm!xZVG-kp|DSQfd5bH4Eet!F+&tjJ=5)KFY|gPRqxH0Y>jNyg(iC40`O(=lllAKxj$QLapX11?I^6(m+svk$(BnZ=2Nsp^3%sK}$dj1fuC#>*kFQYXF?N5f*P?#2-A17fa_P9zg1H6QH~EFRHCWI#hwJq9tta1c-$kEIFD0LmUB*e~rPy&+ca-ZK$wf{N|IJ_t;QgfBo(k1)}?U%@4^8)Pl7iw!A>#O>U{?90TSub_Be)APgU5DN@PmA&}KY1UPkR8m7AT-(}++V$`oaf7d!Lav;ib(yQ1o)%8APC$(X!cb6|{Ji{>6rKUv(fdVs_;3q7J&@k1tbrZAn3{zc!Z=PR-n801@Xqy6&D6!lkB&E<&%O!$HvU3W|8%c!b3){J&t%`a$PFqQV>1NWd?640DOc5Flc32X2d5bm7QJ}r+o?bZ6J>;fnTj~TDLcCv(O$Kx=tM1(q;}RvnERHF&{tQ1^3$reE?Li!xGT-9tK!eRrCn&sKjc_nvp!4n1b1+!x4%Y4_G(_gk+O21nkjN~(08bw&5DsD~_ui%}KZL=TE~M;eSD@?g&M#1}Q-OKxB{#dwfn#u8GV#99@S-~_`;5L28eX*Y;8X%B1u~Tnx<E{}uK1X?Kq4cD;W_6axY@ZFXUd78At&o=Y)-ME!t$`E7j;w^&}v8C6xdKjd6Xv9kD)-|SuJauM>?kNB7WN(VbdWgT2diJy7FUFH`abyr$87}(T^Z(<IwPzHK9$q8HR+vT>92nFe3mQkA)Fd71ENQef9_n93I@NTpI-fGjy)IL(hEV@Je=pDAOnqDj05G+q;)+v1Gxkc$)L1A+X9qqV)@lX+wpz%U5;JP(fT!ew{JsL(8_kK4&U~p&`afpo-NZCBPgAM|f-#)HRgG0fWoT0O9m2X`cZKM8Q_-B!<}6L~oJ0$1HM{5|55Y*wR=GeQ@iUB~(g0I`){uz@XKf6*oDc=ZHERL>nOi#^$1Ur9hK}<s~^G@LjvJ2WcfCp&`2pW5i=1AlcPJm9YfY`#aB2p)BFkoOpHgP;*@j4RNKe0SsQXPgnWWn&4GqN(7QQ&}H$ycuqfT*8KHa(wvGN0Tbntq$cS;o&eqRv?2N=MGAz)B4+133BH8b9#|zFh^A?1ShLa;wX?_#8Warr(3ot>EP*TBUA(6O!4Ufh3u~yePKOFL3*UEWvcr;L3lse6K{Bi`o46s1-Gue;u6lkki`>rQBnJXN?N<9EY~1@RTSCLh)sy9+L`B@f2(1cfgf}$afzk-ev)zf|MKAgY(4khI=@}E5%KZ8=4G~1ho9b4_X>=koL5DJxj#MDZVo*iM1PGkhGnxmDusmLXj1rsxf$6(UFLnXuvUc!C*1}4DAZLGIlwi3&nzxV29~Kqjzj^~OIbM#xZGK#ta4^hO2f$$q4GY~js?<G-uy(xndPpw^1-d+i_jw->5-e}c_Wdpgx|`vxz!aGj7@)hM0c^4?Kv%6lRHMx*s;ea@K>r8i){;FnRKP`l0PdTu!>`vmpHFu;?24+yVcL9#R+dZZX84qb_7CtQ0Yf6^Z_=oT0yCIT)krM^LY2VyxK<>QnF_JTJ!O+8zz{n&Z_H32%>DPU{&P?IXD@W8|IgEA*3D#MihUs4Gi)*qgX<y@4zq6sOGWQ_>2Fhi;#l`0s0jn^S(Uyh7D~W>iD08=kw6uA`(xYpqhReyjqVb?H&BChpc`UF*7XXmevi<yM4y7yKX>Q(FzDVOBwa5M_({83{lb7S0v~Jb=Lt3fSgpPMi#i68iFOQ(C^J-9T!iJ+MTn|xdsWZ8W|6b->KP{pb#x|YeLy%RK1=Ft(+|r5l~fP@ln=|n!V&)I%{F@t;2~+Sfn`@B?6$y4OBDqfll}c~<Jf#v9<Q2|f_Z%e#g!L5*DsdfN^RN21O;LWvnsJs3WN_EAE$(n2pxH0{864qgw!C(Ofr4H1PHoC6^}s(Rk*GD2akz~5^c#n-=BiC8y>?CN8i*S3v>tUqw0xMM4)XY4tMGSXSgVLx0Ku-F?XKsN7H3M2889MBJ2jxz9uxS$T<D)D}246)8A_xaFlzjoE5%f2xc^)JfM&o9EnWD=yI{M%(i#NYNd5+w-gB5MMRBQ&@nQlrNv7L&2S)yf$egu%6QW=r_?`>knW<*NTq+q{F02>U-&Q?5XA0}_(=A)DVIIH(wM*9Ool`w^-RSQ-%KFuR!wUWppSrEeZ1gV`pAtrUZ7Fz2)Qu=)R+SU21Z)+fvyv*sO>lVp}-iKdn|nzVf}0JF>@4{%aAecJIjl;ug1w>g)siPK22t1wB-TW<<3UAch0?IL-QG7(<8&+V1~voBkcFkIUMJP8q$1}BtlU@KYr@0dVt9Bp(sP}k#GNFD335fVJ@&gFd9!b%EVZWmd0F`M_{)}qKR5u88qTW#?1$G&(I~0%Y!YYd({PPY(xeXm6}DBoHXW6fDwMo?Ij1s@TYn27=gM5Y5ie@wTvmt8qe?u5H9cMBhTf4`b4Wco)N%8h}o-dv%){jHRD9-ApOH2!PtF#(&xyB<&401cZPl#Sm-JuPd(I3&PWsZO!*9$@+YZmad`w2O(&i^2L*~J7r*@^0|f41lcQWis&VE0IhQ=JRaT}J1L6TR`1}-0I)hR;VjfmL*yWE>I6?#Z!x@9AaP>#dmxNz7Jb(|a&GnJAMHw4uT~7gKYy$YAx5NCk7z6lPBgL%r*wp-A{chEo6bN?k&OALlV^er9k^Z-33WSBY_3_obwF@FPDFIbAIp9F|CKMfWMlXypB_MyAGDu=n%#}R4a)T+*NECluQ(zt!$T!mommX~B#dGygQdSZY7RUFPrceUJ!malG1qWt<^TTAH6_`O)K_<PH03l9Q_N*izEOtKEzkz0`+}m|=T7#M?LuJf0xs8t5YarF|`N^~CAoAT^Sf`g}jATHKklcMzAUM5^KO_b-0ze2V>Aa_mKx7`$G%0xvh?=Up@gjX+?CQJC@0OS}=xsk0IM8TCF}{ZajRxL&jRReGwsz`$M|Vrtru87BK%_&`(1ZX%_*clv9$?<|{NZJlP>Za-Uix)|2J`)?XPsix5)mL|Re7=LS^QY>Y!Umuv=}5dJ&Q%YfyFywR1_7IXF6khly9GLU>4|wo+TFt$Z(@Plo(5<#YF7P-&o5e#*%5dWNE=ljP=s$k^2^idwjn?jIcn^`k&kKED$TAs$EAZFhU@sD8#6ss$Iw)Y7~gMzLj2eiVZ&MoxVS44Jrk?$M@}$XUSy)CSgp0IZQF{ZE_%54>TB~KsR45jLMr5zYy?Gr!}q8N8m~n`F&RK5u29MBA2txfdTe|rzD`*<T+%Dn0pu_pHsqidL~gI(uzC>1E{CA*FQajk3y#tPbxb^b|>&T6?OVT1r1`PbgF}~cFT8i9+UOLqf435ywTbeqnJ$;mVfJwvrB=7$kV<XXQKt~qw1jTU2|ZBqeZ%!Ccqe5f$}wiITbnd-X8dvj-hqYd`TNqpmcUON}kgZ`$<>#Jtq$`HJ463whL5Ix9*l`EH*Y()VH4=O9QK@S1!Fk_aZsi?k=2ApmA_$&4&U50QTN_Gt@APvSMeS!`<+#krmT(XXwOcZQUTJH)YWc_mu-?O^2JkRk^3SwL6N<AOllQ4Bzi&jD&8Z&VeBal6Pw_?Zy?w25ijC3}?~Jmg%LG`YgKHBJ1-lG>`KO$CU6en=eYqNtrR*zmwXXS@erLOI!_1fOrqxh|U-LHY{lq*MOffU?X*x7Y5Ze!#>PZE0$POI|YJp#@jZ{AZ3w6B}`x?v5*f#pHt55!z~U3PRzN7aDmk-Z+od_`&pzjwLfWFn*<0on(NdS$)da4K6q>&tx%vT8KGxl7M;_t&l@U}kwxcJZdbu_pz%F!N*w4~1Ct+~&5F*c94JKUS%Ki3eq2+-DvQpk6!i_xRtp5t-a9?i7`q{hHE3EE%-Idt?s2m=X!AF0F@eY1e%+(ug;_(knw?gyJ-VjdWanE=<9#WwfyZ2R)^onYnW07B{9MDbElFqadfBW|JxcWhv*-_WejRonkJxMEY|FR$3kOE{8Z45OHR4O3N0cv~HU5BT+I;MAAlA%v=H56k25m3T^_DY@`Y3}!fsoMIrDmG~p@r0?4+xv}rl55l6zE=4^+hi*Kv9i~2MFzjcReRh4$2>H8(P&yfiY&#m|dSm2TV>L&5x4PBxkCGzx!UAZ2`3VQfk6Ei%yk3#8PcpbgK09Tcq0<oT|ZVkP*N-Iq3z;ZyfNxS`SAwXOcDEmza`o_Z(>MFuo&EqD$g8t7Q(%L4^?OhLHf>#v!jW-r)g%uB7e<1G@W1gMpj;W5CRlCZN-^-m3}zdNr+MjXnb2<Z;2Xn6U2etmJv+F*M+2x*s1Lh#tDov^WrAtX0p{gEyIUPA+j^7CE@@YZRC_a<1Hf0B^E=d7z!*C=m6CJfYJpl$^}%reB%1`^O^{hRh<5QX81R9Z{fh%lPSt49Q+&k#8qc7AczBbUKkFsW)Mxz=1J3Lv-E+2v=rR38WN=v2_}~Q=nVG{50hQ!j<{<`F(Ghc}D?%X;YRq?-)DyJmTBfFh1WtsRo|{BLsfZ1%g@c#S#riXOSA(TPu2j?oogFv-MEpz$}z+QT9(33oX?|qqj^3Tg6V@d4F*X?}WEU3WRyTs#8)x){sZV_xd9O21~?^t>4|r?j0VF!p<4OV@a#%$zeRIwK)CtYP-NDz!3UJP@&-*#-rL7%i5!i0wJ4vMY)VQj6}&h(qL!~BT*VRel2of1WpH)SI*fs3yak8&!NVBckxb2@Ho&tbXJdj9|H%YYVVN6movSTH>PPtS`KSZ`wQeR+U14dtEsJdUrAeG*r?}qLYF1^;J~afs&ADuED){suW+FIrynP1L@sA!_xBblQzeJ8`!aQ&^$-Bdbm5_Od`W@eT~9uLYn>Qii21wvIS0nL6#M;m?R0`1@03)CrA;S94fP>reB_YQqSD;;Ee?eKue+XE3bCW!qyBXY%tFGUy|+SvzyLT}qrA!-1}s%RbZ?ad-7&qN_`V6u;Je4<{z<Dol{Wa1*-M^77)y0GE1pvZo9{kMd4VwscualjD^qM1FRwa(O-Q0OHatQ<InzwByL^^5TCvHs=tJZ+fP<pPCzEf@nO3>`=i1nh0l|l!y=p(6vGsy=lA_Nmh9CpxGWKIeDM`>r$vFH``W|-NyFyfx2Lol|VS{dX9ebS*dbNTHtWGrF_8^$wDIHM8Kn?}-<>2%Fq8lMx`>j|81X<@~1V*nj(jOp0INGdbjRc4;N^;(VkiL8h6>Q3(td@Q=ziLo%f4=hFp3?xcq^}SK=1|F(cgq0f{PxE}Yi}-X&4FE_5Aj0`W5~Cwo`VTaXMKn3We#*tgtJA;PRiNP@MF8W%r-hwMYhY75-7l2V27%&jy~E7L#~P3XnZ{Y*F=QdXn-VVh$cb_D3&-78FgxaQ(%mdl-p?z%)+qsCRX?g%cB*1Q%GB3P;&g$Xn0l_G$d#hH>r=FGnK^68|o<MOa$}p-D9Ib1XJbeB-%rPW1tt=Iir^oMlkQ5X|-Jr`x~gTbM27>1L$w%`|4cA&eGqUyvWa~+-p@KSvb&(xHs|ky|~T7u@u}=+QPv`#PSfolg2Vea_yepau}nPVcDkco(a8HDd#C?!kRL~4>dMa5Y|-LD9=!V+S_FzwLfJJ!<r&d#@eMPK<KAA)7fcIAXNDzuhA*|>P-CBr8LSqlHUl(Z;W!j%A=uuR1bb{lNI~{ICmFLR4ms{3<|t`$vpG)0SH30x6V4ni?oR$oFzu6&Y8I5y~mS7B{&h$5v~YXnpl$FU0kK89QmrzszGx`e|*pyZP<VybEfFo)F`&Eyh!RXWuWz(cp#Kwlf$}ReOZ>h&0$?{Z}OIg^m7^FvC^{}OMB(3shE`lp)=nbM;UGDi4_ja;TrILavsV*dBiLeVq8}y{h9)E8M`|EDq;rlqUK9#en%dG<s}bMV<Q7zzD|b+7#LxC>W*fBmL%FDRC!T>XwG_O4`@lfk7XX6%tU5AXd;^ep}+K!_ha(NvEo}G%4NtbonEPyEbF8qPZ(z2K;Op#fq?3@F5G}&w=kDlkekcc2#4mI>h$Em0=9CQyU`ioCy8|-d`>oOF&@s_92FTo;ZF{9U8(6qj>@7#u)a)zd9!zU5oFE{-HQh`!X8DMl|00^9_nr1H)%(NoT+l3JZ#tKj)JNbnIBEsQD6wde(jSJ4vaAZTcigk#w5g6=7iLoo8{;(Eh*72WlWI@RyxwQM`WnbjlbFL?L1Q;jA@15MA#sHVS}UG(VSh@1BC+JGymnXH?zor?$J28<~g5$1lF6H@&fbbJm5gk98BhCG@}&44*f?xT7{U@j4~K!UDz6$)QqqL{p3p8=F~^<SiEMOs00YjhRa{ClN{(K3~!Ef1}gg^;>+PNG7AV7G%{W8Rb>BYiv#m`Iy@~>ATo2VHDHQMK!G_jvLh^k<k7%BI<j+~{6J`bpga4sBZ>2G=cv<o*EZod`@NrK`Wq-id!-agyn+)Tcu{98KAHeSq^XfuQvyUjn|=WWx~xNSQ)>lsUPhRPmyxR#(w2E(q*YloGXaKJAtzhUyLwRwic3W#K+vvu>nzT*Zt;l#n|rvQoppYnQy`q#d;4tlLJft;kallgIncc;YQkn*;y};^s&&UFN#-tsLqiIY)8xAJ5lD-S7nr?}0I}{zIwf<UdnAo744qW$tMYuIKTUzId0m)nz0Pu=%WJ(pP&=FfA?P3jMq0WnFfbdCP`nbLy8#cIjE0r~-AR4A;wUKo+G8QL1eil=nGcwUPiEyE3D9*#-{*W^lFQgt_ZO~cWVl`ry`$$e)kb~Fly_=HFqypw3HrZS3?l(Xz{U2g2h>G;t1#tv1!7EekFgCCAXGs<bCi2t-qR>`0t5?=o-F8Ievka$+?Y`=@XekaBogTVdL94zSQFo(b6W3~sSyKCYj<{E*+=Bs0;g5>15e9GNa4CEjc^oVp^W6q9_W>U&6<P_RD9q-_iVd)VI3$EU>0+#L>5MY7%(Y$Hag_*+jpld=9B=z%Ut0o_kfu$GVZDZjT&s)aezMn`H}rC?;JxF(rN1?)ilXs7ravzAx(f#ZG7js7qh73KBGQ21A_hVw9Cd1oM`zuiUJ!s`Sy_l%kppzYsgYcGW8Mgfa}NYE$R-KVyIu9(ZEFZ%qbJ~R3L<^OBd?3G9Zj^|HH`Ofgjvmd|_P%6QFyFEFO3^8x}(~o>}BC0lM3$R?ze^1Lnxb{LMDPBz*D%qj^!eTu4{QAo4ltsg51M7JhY`)DOZeep4rd1Cd7C+CSk(gJb1%rp~`Us%dK+^}sJq+UrgBVR@`xxRypG92kMV9HaXw5OS<{cZ|KMK*&!?(JhJfBtQrq?RIAGI1uZ7dpidl7-RP*h5}+zf8<A9GAQ$XU+{RukQ)~h-+M{8x$)1N5exzBTeh(1u>+ynNaDC2^KQ&moe=I!0(9xx<w=gpA?LBQz=3)4`3#sN5wHRL<;<gZn>-iTKQQ7&<mTeVO-_@k&`03@zFy)M73Sg-xv>%jLSe|%G0Pq%KsOO`MuVLSgcxS>VIv*A*kVnyGKBe*08wbNyHcSW0L+v3Tb<jKQHH2bTf0Whu=j<KLvOOltt3;>v-Dd>nE?ai3(ystG4aGll^SQj92tR8mndtt_mE~Tp$57Xx^pYYXrS+GFjiKgfDgU*R#du|d~E<h{)J;6Rze~2{*M3ig+ujb^=ZsAmQ+2JEL4;oFFc78%onO@NtJq18^Xg)#k2m9^uKVyk96cQXhwhOHyc0TF|;?|JjVe_g-CSk;fMnx=z7k0Q3((dl0|OmB9)>2QshA#q%w3)n`+-vpc`9Tr&;p^IEJC<89qF~<vUt#AJ7Gh+U&^!`3sZSXtRH>uu;vEOo&;=HJ{Z1?23))0gH6lTE=*mP!Q>zi|mTd-Z8fpGpI;fTWRkxdje?~@{1f5BEgT}l-SPuVB51bAWWrwoPEG7P%9X#LxFJj-f66_pRwtbu0&_Gzeu`;U8ZWE{6Juj#r_1Qory%alu{}pDBhDS`3OfHMyH-iJm!de3RPo1I-|hAkicj(5&0BKo%R7uoSdR?cX(zUi5Hc6>tdb*p`+Td=bVEumh|<~i<tsl!?|!vQ9#2=Ci1Uh-x(|j8`M$^TL}=ul27$mXGrmQx$ztn7@8_Qx9^z~Xc`&FUAC~ufg#p@)*d;~JuB{Kc|-)cAic>~&#FP;QEBc{f8juvmo6nv{7`{tTYr}Nd|Cf#fRvP@H}7fS^60M`YD(3&(v|@hy<UBKY##`W>7;SHB4^aky6Z<Ah(}CU#G)t=<SkD;);xsTI!8C2BL+LwKa{<{n8RGb!WIYSQHjMjJZRGRhKHHff95r%x-H6#IR=r?P&$>zZd0{$JN1k1QCUS=%k|dm>agW8_QO=&Yr!Y0=#S7@k%Y!@@=E}}eSO}(8(wjskH7^cl05gXcD)8jei5MlIt9A<x}#lI9+?2$*wtN$9)tnXUi8CA1Kk9evx1crh&kq;UZ5$4<kFf67DlMVO4k#h8|q#^>a6oI2R#9qoYN%^%tDQOZ)bu7G0)I`yl3kj*&>Z86~RhbO!Ohf{!g&R0Xy3F%tC-|0p@!<(;NsrF$=z5G^|K!76n*vFJf-3>1TFfpdP_Op><eG8!+T~l#894YxcgjJYM=ubD-<4PF{F6m0|o}uuhT*&~<Enz0pe`K$?XBneI&jbeHuk|GUV@ebe>7bixNeHab`3w8014T|S>izXH>A;C(^c6W?!ftUCz8d7Z9spnJELXDA&jFl~8HUwp5LV$@a2hY3tO0b%d*83n_<b8+4JSmnSx1U_}uRS#sGgkaR2`Psg2@aM*$vPYBqBRq$Vm8u$WHi51H+ZRZyVw$@Muzf*$|638(F10KKoKxMzz?8Y4QQd?D=w5Y~b6#K$f04x~1MDH73553tHl|?8D~q3*@_}hK@VQ4#`M{K#j~51731s}UIQ}P|iOOOvaMfeM2Ve|LO{8*x15+C=;U3<9KEZ~j^T8VjM))R!Nj0zRmLx4qr!`p8M@&_R#&XGPK;pB#IMbRPr$7jz-tV*@=h*~9)ogF|Kud$kq(KVttNxo;917GeHoo3#PaUL<0A>cS_dJFd7Q@P~6QR%qh@I=(69*g!l<<}I@i_&;iB(@`MezyHaEW%NIWR(V^M%In14!vDOs8)IOzCNZrB`NAVoGoD>kNqTs^9#2!rY&n!!)89n3P`fr$<TY1tz5@q{2bpRRaY2Zqn<U0(02hqcP8cE)AlxqN*@--i&aS2z{o^TgI5+p6Nhs{mOCggdO*o(i4`EXWneDJJvHI0lNOr{2jMHjOyRhA&plBsQTC4xM!V|5?~I7r+r+cz#QtS$U!7iFSQ(<<!L&ga2VDbe21G(&)4Ujt4F>7+#R#}nx;LWkNmI?F+UxXm%_GEu?R90mORf5gA9`AA7^M3D8O{6{vuxhD0lYs%_g)%<)&<Rmqs|_u#H}&NoflKrXTg!$;*PnqH>-!KCc+YzG`oN{LAW{-};yB`?5dm3xYg^eEPp+*Ia-C(Q@JpE(-+0Dc#`FeFeIc{qm@m2L*y}b|SCIfmv9&l((b69Cn_cIpx4S5;6y>p*SP|E24YyBiQ3~r+qX@Mp=OF!S+#QUDXm`7Td@7EkXl?w9(mqYr5Lre^#b0t*r|&yqH#77ydA9mhOkQInYN?-)pD4Moy#92!@_swLT{~(6#^XAA0pQ4ve8lN=3sM5Zi=aY9A5`gk}kx*ASXMvi+el3pB*4wD!{y^?E|AN|SqFzz;Ul3U=G!PYv*;%o5xg-G!Id(Kh=q4BAP96=q$87_rmXA!F@_sLrYLUYz7WVD*)0SUJQJuJ-yX8+o{by5(nTWQJJi)tOlI0pb3ie*7--H&cWSa?%=g=p$g)RW7Ml8XA2}@woY1qBcnXHOPlyEm3k-^x-6{%GeS58-e{}?d@y1_kGL`eTWQ{^y(2$d&on1{H*VtVu0?59z1(|Qf#7oluir?Q2<lgJGFP{e1ZC9uTt>rl*o-|sLS%c#(^Mg@+yNsff=OUFcB#QLawqu0%WNGWkrBAy%%E5lmeLr7-B;s0a7y~#6Crxvw{zpBUfMllhkReUJhrJ=nrIlKQQusz~ZX$RnNhX9gAMSeE_>kV`v3A!Yaj%-b-aBft>)cr;SE>7!b~Lslqy1r$A)t)#R1gd;xuB@L?3_dKJ6VQs2sfuJ!e}&l*rAKzGYE&S+g`i1F{F6x9P914Zce^_gSwvxoAS*c}7{EHHqf(mg;IOBRi&^u>Y<m*gQ@>m8bQQS}wpD@}p0UY08~V;5qf*5H-NXd%g^AC{%S2yO~mj2B|STe(}LbBzLX89J=3yIHBx@r4dT6mM<cT`KL1OfW>$mF@Dj%_lgA$3{vUQGMh`V5&}@*!x1{TbpEZLpX<(wk67m4NbFM31;4Ya-e&9H!nEK$fx>%?on_w$yzZaz%1Urq_egHVGVqbyz&O*ps8Q`mjTpfX|>wx1fShJilyH?cQ(pt6O6rgc}radW-@jquzrt<1v|1htI-8AGMH94T4|pyFmF6`lK`E{+z6)=b}f3EqKR(>x~9j|FVBfHW=ZGdtFYQgRuDfN#!Qb=*2G<bP_6a-`Euz>q-;nGGBkxheYZaOfssuU$W*lNi=Iqq=;jrAlaHw}w-ECRVjpln#^e>|mn57*fvCzq!7m1rfVinjCl3xZou`YB92lWA?s<~~O)mmgAsAveBIU=iSZj#gh~%rexr^P1^aySgC=g?<Q~zo<15m@LPM>$oOH`iu-C|Thr(YzB%K8H<Hn6GB68kpn54=?Fl*%0F+K`1cjzV6R4gv*2bEyLB$Cv=!bpF~N_lK|>k+x4~NtO`15$PTlw|Qk4uOc*6S;^Fnl2Ow~L%J%&2G^pV>XrA@!pw=dZd~p?LfzBxaXms)R$gGm1*oxt2@$Cv*76}TO4yP4zQ{vDm=NhUYm^ZcVnU={pJsj86JQLjE?diG4$ML}N|hOhI~wwkVF&I^el^n`a>EUCFS6Fs9~#59d?M+Uyk6>~ZfTNSiLy&mAA*Jby>c|4d*`>zF#*+w^Q8&u%~LID%$Tw?u~6=Es=a-{UIXjjmddRCSpqcjJJiT9$*TS_%aRa^b$|5v;9sO=7aC&hO*w^spV*S$`GM_6X?{Ko;R<L!yz(s;;uRnnqnR29x)CSI1?-=2AQTMk=`yB3_ZC<>{Su8V3e3S7D&lJt2zx*d*uiyS@;s(xUrJ-RDEfhE%+%{W!t_mdVV&|*BTV0PpXWLk;~WUN{}+j&av-M2XbDz?d7jSBhpH7*py5y)taG5tc-Z*aIj?gdt|^*nj*#)Kf%f|y4s_cWN^4Cb6q^8D`|o()Lq3B_M~#OUAJXO>5<*GM!2x>>NC>r`X1%}|Ix+ZwV9raLnpx=)rh3%;WoM!SUBC0QK!X7Sbo)|>fW82S+gAFJ5pZGY?dXT8;$CLm>=U3Vovlo<b2-A2v%6L`b!s6^B@rp=sYOOw@O(*4QVPVyO+D|(bYv4gBjd0{s6MFYAfshRs6N=KEPLN^%=GDAq(Ep|vG>#WF%aP_mQ-bzZomjrMk#GD^by##=R4m89r)YW24hPDSQHqc8tvdHH}4Bx&_?U@G3|Y0Gh?1r1&IW0tN!-DfgpBr=s7TAsL%P}g_jD907&_y3Uo)HIi)kkfJSMi-F#r7FUSUdeN<947v&M$fJN%zDA3$4{C$Cju2x9X1I&RI2bC^XU>=0ny}KZX?9Vg~bc6wEY0>6c1K3AVJa;|<(5XvL>-Sv>1VehM_MJvHzz{`y-yS$HB5HUP7z6u@>#IkQ5msf)yMwebMddBw-tEy<1<G66(~X~md2Ew*qz48AW{^s$kvay1++bmXTK^I1WVM>hy)Al61EsyyC{d><LP~qD@<K&{BBP46{OI9nNAA_rEl;$T7t&@4!`|fy&sjAFhs64m7{C+=JQiu0z&{L`>g7!@FvL#eH#98?goN(IjI<O<83By%bbj4Z#&cw3ecl)O)ssO*>tEa5^8y8$cAPZr8=3gd__zvPP+$yFgnCX;U>2K@)cG$$y-cN|2N@mw5H#b{{XUFf=tK1CF<jfpLw@;U1Vc6QKDOA0q5SjYA&r1XM!~1K^PRdgBjC=GFvHVFzzD<?`PG90F@4@S1)Aa$bwA06McA^fM#BY>X}=@ICrltBB3*T8ygI_JI^B&@i}XZNAe^V-qH+F8lrh$1t(i9X$Y0@WFGh{m7w&nXQi>GbP#vWRyTu4lf02Gw7DNXIp|fFMl{G?do(}^~MCb9Bn#tsSu?dWLHB5>nLWPj-=RTEPh)^M<wOaN9u@^IMaV^jsmSm?IDJZw0Pw=6_8oX`VGEITDpAoBz7GNHMT603zKpylc2mNt}eHf<dUp+Q`2COduvL;jtg!G2E7Sprr!_cVOexSK11;)5o1bA{IVUUzyNCvq6`luwT(;k8hrPK}eNi7x_;IDH@Fj3?{d56W+6JJRA{2}w}!4GUKlj_U`KYn-~GQS>Y&`V9dtzwk>5K1kRp;90^%RB@VLjYd;k-u@*Hg^B?(se4ULmq+mJ>THlAjUxC(ly`TF(&VpuKE6s(Pon#I(ugn2sxsi8{ZWd8&cfUP1*>6g{2{DJ_4bk+<9g!G?Lsra2gwlhyvxn2rzFn%WihLs!a?Avkrc8Vhpyuysv*W;va^QlU5KHV+qQ@0x{zfV-7>qV`yq3w!$?B)aQy(k4C;#>2HjVA7jg=Zs}GHdJ1$SloK1i?{OoPO5%Dwp+GqBg*eM-6beM?Y<e>&5H9^WtwW+fi1aooc_%iNGM7I+M>;C<N##k}u^3|kjA~E5UbCS>A5tnN8CyR#`Hq7J&l<sehXBhSU>1PX(TFiIqQA&EL@`#%h}2r^_L2kL^ws`?XMuqGDnJPb4rd+cLs^U=5(0sl<`DQ#y24VX8O~DO-hB2@ZbveYA6Fdcj?CQ=jeW(K`;f+QG}Rwtx<KneJinMRT;QV#3N#jNySmOM0+oJ56_|Mm@ekA6H|c>%fw4JzOB|Sm%(oWnQJ_o7FO)q82591n%hR2#ww9-cE=ADC6%HKD01D7ez>CR4rQ;RoZpOm3Y{ub+Zj3cdnoSov5IyW5VsSCTVHaVigc;902MHc6V`RCd*wip3d@l-wLZbNvePuENSV**W%26S-aQ56s7=^e`$`R;*#z;?1%fZE_MbQ)Oz?=Zx19$D2W*=hAY4vr?sF0dqfg7|u`^_CQ-{#KJ_Pv&$$d9Ic9)=_2i6v@BK+#A44^SX7?dIC!^q|S223Xa@NyW6{>iGy80kt~iA$~_=y@LSx9Sy+)Jwf?`#CnIP<QM6rxn|+x(+D$`w=>4y*8~r4JtF|Ao9_9f$Bcz2gZhFC)bayoUhgiRyo#Y3V6im9O%G`id59(jVyp&G@<QW@0<o0kjeQkV1E_Qlzd}v#kzGy4P$1m3k4oKVz<kCWUDOSYUB95S)9jW~O2lKs+h6inpUB%6ngtE?$4JK)AdTP0hGpM;QOPk1bPu?R6HPHvpj#a^Q)YeZ6JQ>wIDGI0I0hfX9Ukq22`-@*2%00)3LI{~ActT0i0WUP2w9AsO0=YHzseVjdt*P=(+}2+ak+m<l_OgN8KR0lL4gpnkjiluZjP}eKqSfd32aINZp*S$jbUa+19j-N;YZ47AOU?wBRHPjgDRquC#C0>QSZ?%A?!p#vbqW^JX~_1A;|KPLq45e$~6v*F)SpGb>r99$M2!57#zaR;;r&DZY#=H8U9=jBxxi<kz#8jeO-B(H>LE4#xO-EEh<tMPl&QLH_f!g6O!mvlPw6Oh<`S?*N+KSby=zNW)iGYv2=67fyfvWhaznVk$^7EyLp@&*jS<})p|Kk8@9;ih4?;-jL5!Ld6W0Wtn5ue2}~3inq1pH2Sz9|xLM=C7`AZdx<r96rZd;ydW<Fxn?;W$P5vi~%H=PqO%bvfDV1fRNgFc_StN1$XqQ<Gsdkp%X?P@y@zhRpQBNsCILo4bX6dWGoAzOWarxROhwL@*Kwst}=UEIGDvka5mIK|@@VNQCw9SWw7*|UZY|3J=NbQsRolf(#bzd=WVyGHh!?4(%@ej7MJEi|VEwq;ATE)aAJ~$v><BreNe5xTLkGRRSe?4S={eOi3SQh2|g=o<(&rtTBVgp#ogHVG70u^zF^1-tx7AAq6??jXV<}fEOm2M1(PR}ll-zm^t3U{|uSyh2hzdzOeoaI0);a4Ua1;$X;AuFrbSR8Wu=tJ%SxLsDFY3f5c;|)~PA9C#rsiUtwrav?Wr9~nRK6q$oG+iEb9Sm7kve!J1;;j(7RYfxkY4p1o7QE^lG&hGP@$?bcC9+P*<(vSa@a!im8cu)^$Jk@}n*?a?+}9%(&PuQ*%}1gr2{4OVxl#?Vx5u%thW7NX6E~G&^G2WPl>^7X_3s?-QXshg&$L`80b<*O?(+i&La1raH%J-Oi)5ju1n63mjdkxkVt86LLnttdr0>Tw4$PrV`od=sC_P&2>;aD96ncOzSERFg!R#6Zy0nkpT2)2LDbSsnk9XgI$56X>!rH4Ozz7-ao_!m~sG|PHS5J(cT{QV@ZJ8LuPjY$<J7EGNv&0mh6d3+M3gzSn2f7<#{}+?_NPzA-|2*WV7|0qdjg<i11o>I1J2%0B;Qan#?t22v1CVj%6&U>h$(#1UU0QR7<hcxHS?}(66)=6;jg}NkPAiGjr`^#Pk-_f-G<$P%0fHuWMPow4+@cunvi9uqpcBQ=M}UmD&X3^?UO`GpY0hzA7G3aCg#&Z2<Gz}=9GHg>V;-3TGsrD%Ka{lZ8O0ikjhJhmZwEH^W{uU%CP3_g?)}9qs@**mIMB@|P5$!!>AY#DbVh-Jsb)JQ+gO1ZSz_()6zCpE-PL<~AZ3s_BVVGxes3a+g?1^|tfV6Wf+%05^*G6aHhSavMc0hK8RsG($V`;o+<iPs+i}=vNsa*RI=aE;3dkSw>s}xllZ<hfgz`aB>5~cCC=k5wg%dWT=y%_izj^;=sN5~IJ}!N2RL~%0v?AM5guHBIJ9sga`|VnNy;`O~$erE^pL&gbKK8|}EO(o4{PSbbhDZw;=p!a_$O1MA&`osJADF~p0yOm}SHD$jmti3s`S8j{09(H<&wBPgHg#RvVM0X-Fb0W=?z(45Vck(0i&q~3_iU@|8B?rem6~&YlxJ-?iH|_mit_iHB3huk<{RU^i6ahl=e_ZyEz#&f1?r(sBMcQ#4aDVT9Et?!?(NrCrjM2YW7M5vR(s}$X*62WVpcMypus2`P+ON#Aou}m>V;5X7FA=#@M@Na*n0X<4wHvOR84^>uX)hE_sm!x>-mb4X*0%JE70*pQANpN63LDP2s-n7nzds<I4!p7!l+^+0Md)v7?aQv5}<28m&7kAaA1T?u7MX}#&irDxu$To^%1yQX5XkcoWZJAUEFs?3WS?gD#V%BlQF~$iG0l8Q6QWwwJB{Q%2pL9MNAjd3Y+v1SXHkRG@_MJ8<bF_7!dA)OR7be0AnCQ>Yrx7Jo3iB1Jh;%P|+l<5Jn#vbp)`PtF$X4+CvEtN-5S=PxI)EV?#99mrj_lkYeFHoLl&Mt+N5kU>)X0=Wv|^LDT4sUvEa`?|zwYZ225_G#@V2X!_V2cEZX-A@Kc2c?kB!!)2#h;<?=zgMt#EDi+fg2DU;F+m}>IB)||W+4p{OAnJJ1ICI7%*+p?@@{$b#CfS$IXf!5+Np?AxScWA5f{KyE!e=-zMzg$Fq(CfSoYoCSXUVn7{!HhvSt33Ji*jeME?Rv~de&pAUOfq-5uE_BXIrmQ<iH49%%0qFpoznr?bF*XgN<m@I3D^4WCA5*c(=qx09E)U;YwYO47eO(_j8*BE1va~;mZ%j^*5;0K?00%(@~U5@mbp8DA$6%KGaf93d{pbMzW+F=!REhoc{>t0W@o*9ZG2vi3<7shsdylL)0oQ^w#Go(5T)k;f#D3RCtRetmO_A2$7ox>#3(eIL8+jyK86scyO!Sn$2`K8w<C!1sqF^C@?g?&VfkKIZ;oKd>FVdlE&~{t~o={QBRKoAp%LKD2HVB87`w4LsU@@uk^K-Hw}Wg<A??0sxiaQTW}h>3umGP%swoShe(N4%_KnV3e`R-abRq^LS1rT78+7{?pf#=r;>7mqE|EcW2Ud&b=u%#2iliM&v^@ujYu}}NJs|!6*W}(A|10N93RkdZ3h$$904~KIZ)CcJ_5lHTz&-}xd{xVq|_oB8wn6Z7MHs-5A=Oq)3&$$DY^IV){@E){4<0wOmbF#1p3=aacgZ|J6qcrPzdbX_T4i#yF*~#s>(1$g(%`gQ4w~S{n+Nf7&rz}*V(>5;8;u?dB4QnK(!^NHIe|`)2p$<FPIQ=udS0)ttp|vjGbT(bWg1LGnv9pWs_q=Y-_uCz?T;kG;Fu7tNrCQ+QNdyiMpf))$#aujFzzi$-5ge-J6~`6c`b<2?fS*<?vG^ghEXf$iMcyqiefOlzP<#4$Rx}<-jpa2zovS7FP46efZ9Ss0gfuLKGO_#YOLU0lGW6bgu>r1x9!<@WmgxOaYx}AJAq0iP8WefG0qAW-c3Eplek(x4sinW{bFn(oEtY{xeRHvPD31T3M%r;+Oyf(7)G_V?fwT)yv*Y+1a(^gCi5z=7vldnUW+%cT9j;cwbiJlmNj#p;{XWFb`@Yp2Z!3t0NWX^YkQ)Kummwb5RtC0qpKYi344mWV5P5JroGdJ~p^lDL|ABXR0j;Fox5l{aE3^Eb_xIRyZ&RLXYi-W6mB4pj1<vXAEVJfXyL~q?%fR5i}8tZ<|>90kR^s#_j%!0-?xj?vBP40_1vpy_H)ZYaAGkptYU=-DuUtgjPBeT}H)%>G(cQ7pelG=>E3DSX}`spL~7Z(6~Wh<VRkMy^R^>yP=Xu@w!vl9`pepHmPWR_UqQjAYeg3@mg~Fozfe}x)!6n#sOU^AYml0%z5%Cv(zg*eZ7^^z71tJ>c`4KAVS><7JSJW>h1?fzG$yrQ<p11wnY1AS@Mu<j#2)iapqZGU{$rRPiW9AK=}(XmO9mgug1}!0B$IkEkI3-)|?b-?fu2mIV|TRa&HL`#DS++AK(P&lF~nRnB=GefmHc+NIihS=v+LV4t9zKLUO*K9bD-8#C)Kp2U6B27!`7}FhPt2h%Pi`c?U>QNhHB`*$7~<*har(Lz?dFjWEY(hDg5#QQ;i@=@`@_<%}M1CI9?}ubMGN-J;tKC8nl~bc{)XL<Oh#z{U`DEwnuDjeQ5Ic8Xv<>9(E#U7NcxLtWSa*)T%w=~WguFbg?Voxa5ImA+Ra%mGBWr5PdXNvA+a)-=|?E4$6SWPu;9iIS9gfxva=_<}}n0@K&^b;ff|Widi>KpEHyG)fJ3!+Ss_4~5u`bNh$`L3nwOn$-#fY5bbL@@TZ<z;uXhzEJmBfjMLX-an*rs`a@%#(s__Nj;DI7;KFGnvw6PC&W+}O@8VJ3i%Fhe)Bg?#qwYQ8X$y?cW(GK8sL4q^Qct<6zCe0kNZsMHvzhJ2h~cqcEEw|Ejleq5tkf@Z5F?S6J}DfFe&O0N&|7*{48Zgpdz<5b1N<`8)#Jjm3~HV%&-YyTeUYoIu|7lgv4p7bG5~RP@^+LNhb<~j?@x|yyCzd*2x~+abO-u_L}XZz%k%FG1X@ULR@L7#&@{@;jmux4S0z1rruu+q1}@g7-3t2J3c(FqbxlZyuX;mVB_s2U)ecW+5dmfn%obhthdVJY-K|hQPg{+_J9I0m$m-w#2a9UPCT{T0?7Gw)_kWIc8;F^?U@nFXQYun1?GVz+gX3*z%fYLGl6&ontpP6lu%#>MRBQVFF+)dYT<#j7#v=IV*(Z_vIH?)OYQAx4TcOgcS4My4D|4g6%%3vMf_qt)fo`#C2zL1u9O1N*PsSeh!GUMB$y){Vx3HDWmfAUDA2XocjlRJtOCKUxGlG9#7+)T=2h4(DqBl|*gajvjD`})^dWaYJY6xxjRffKhx4h{+}_~VhZ=67DYv<8=vGQh_te+Rn?xp+eMVts>1d~YB2$(qlHBU6z4`&0Ed2HRru6&fKosxwtmV*Xn0aOu47ipwwY=HlK&184`!F<mp|bK=06xUnh{V;~4<8hWvvi_P8l9yGW#;-4k;7&wGLfy;(K;JbZ2qBoG;}v(KtS^TPcQ7l(D#=EjD^labn~UC=DYog0cL@?iCG-_5Vj1~sqK5f6DKK;0%>bfhh=THReS%l{ZfAe;<D0#jrQk_QGfSyFO|a>Vz@%Q4$9UDP1%kZ&g@1GO{_vLTGBc?0Y)HD;hA0t40Mal*7Q9e0g$}7R?=0<2%z@o_O)jOz~ArP7d#^X&PeM;isqg<&?Ms?&p6PO;T0b^FvhC=%_$DdLL`{l#v!`%;@)TnP6~9_`p2H<OhsqpvY_p<7!X#zm|?eNKJOs*@{wA85TZ1y)PvE?L1+|D7uD~TfSIOnhizOGK&`z}zG8^QMtaWe{p3Ih{T8~b*2XY{W3s7_smB7!tB&t=%SARgD26JUVe;$l3FjXo;NP{5FaLQy4toybDz|Dprv5RAvD|iRFa6Uu{ZaJs+xNx6@%{a_?fFvYteWyOS<=d9^ucnC#p?s53McRX=Wl;~oTmJSyBM0)_Wi|3Z$5_kgUW&VV`k-zp?v%OMcT?6!}$4Q=abqSs8%c4AC{{LQLvWjpeCpgPtN8G2S%9BsC$4h*5XT9o;y=YS*UJ}U<Hf;3v~Qb*?Y-DX>&e?0oe<&I8)~ihU08kkNuJPE+Ga}2R~rq79j>x#kKivG=@MpEMz<nNVF@&sB5QmKm!~hMqM?Qv#`j4?o?h-k+1}q#f$pF^QUvL+%$wtfoMW@Yx5j9X0$AK`P4${=U9V*^b|^&;}})0ezvzR*wkSYyZ7-ye=rL~xqEpN4g{f|v)2471;XWew<HB#DL!+6Mdgh;jR7ez2Ctt+U=^4H;v;4EC=lnHrsx$oMy8Pg4f#o%9wsBuS1?UEd*laP1E}$-ZQv*nwSy%imZBLOW1?bn=1+^Y(F3X>rV0i>Lly*P;|_OeurkC{f!=u=j~p0bocVBz>2fF77%AA)lE-Yp*X#DTe7*tZup(!{1I(iw^uXUTGm^&u-cq?!niZSZSt=<rl7|`Dx&5vl#=iy!`}{Hw2n1NVJ-^&7&halmi5cNgst(Vn?>_b;V}F3XI~W)3_hws+vf-9o0JerG*m9#JKxO=!CZ(<`Foxq$gR>NvMP}XeMf&@K@Ycegu*rY}Fyv7qBS+(60vtoRFh+eApnIH&yTJo!0?a_t%QtvXUGetElEh^NzbFRc&EWKu)!jRu8FhVy5T5U>NE-KptgjHIfaX>y3RdB9f!_ro)^S(3tcn8NGi_()d+^MdxQ62Rs{Z1{Y-{pi<k3J|@!^${q(ZC;kYt!90?6xwWv8gSJIPC_beBw)yyTEY8=9U@HF3!M$A`GjD%&&kLIWc2=TBKqqgPXeNEPp$?+E`{vQ^?cut7oDZqch*J!hYV-0#Mt9_=tyG-nmTeb61LnPChcBJbZ_z8vlVMuz(<9x`K3MVPs29Zu_s(eDyY;Sp9@URNm)BAt@PSs~Hn2syaI6Q-fD2syZFXjeVI7(pI|+MSU}935Y3-R8?#YvG8(bM7YzoxZj%?;!J-2&J59&yUJA9gSRI=TNF7+fR$_x$$=ORy8u0R`{c#T{mi&l{ed4MUnGq%~sk|OWr@s=F53iT%{1S+B$1(j<;ra(pDTQogb}qq#GVz9JVQi3?u7rl3<NOKP&r*uuGx%ZTjvM=#I(qW%u)(17nyq@1KT{`2_Vt73k9VYR3{=r)d_&=25S@>KUOi)H`^cq(I=M)L+zcra+YQ?ljgo5cszDw7@JvwNp{fr}Zrgj8F%kakwH>M(q|RWPUs+0*IsP`N=ZGkr77~?)eL?{>41qb~#nfGs0Z095Y&ZNcKl)NRhNUEW#A5+|abrCNiA$yN1+c^gfn37D!tKJ>Dn~vaknKKO-^>_2RGA%_j$fjeJf`lL*P^YSFRyVT5FKDf02GCm^G%fX&_>pZW-Hwyv-UQl>t#h2J;yXaw;Ry^UTc{R;rB5xK&;Q+FKbzO}HLZl^iWOzLit1A!Y!4<|^xs@d1?%4Ubv{k!5DEo`L?EAqtOCaDHxWD>8X#a3mGy>D!Gl;@~GMU<lz&vk=r^5u8WVG3a|wOjU@9O#bx;!mwgqre<2e*JI?bfX$`hwTH;$BbbM=xch2K)9>@^i!=W4;DD<>pR+#jjj=F+$MvRwniW|tv&2&?`(~rhKi^=HRx!ehRW@F>wJO(L%5@;Qfp*V(-Idy-Q_?iTYT`$D5j<#k2%UM@m;!Z&(3mS9$RMdI|1|3wfD|qg#wWzTh?kmcHTm;Z~Id@ht*n&*A(EE7uq;!Kb8QY1o)aCwk8U`^Q_7b6d0imT|MAH(2KefgNFm%Ex-PzCOHM>;B08kpHhD`>u$Q84UNqX<4|TZrusTfZ$=*hzd(pTgdvasT@&SaMQ;iUbnW-WdsYXkzzlR*-De_xStCu}uKsMD-f&=uO}7b;D{Dl_d)tf3<DkG8)4Lz<9GEr2S|tw5fv^@6smmHs^4`>;N{BNc+=**@(zntqz61yq(@QSJl7&Sf#YY+#OIb+)_G+DH48{ZqRFIkq)KZ|klE!JH3I(EOlynHM@DBqgbg%b%l=fjEw&A^QH!j(0pirTTP1ZON0*|v_jWrI8A^*>a0t$q)?|zvjd=g*;jq-XYiyW9mwLpr>VF;C?paTxg_a#8reyJa51cd?NdYU=qD9CX9{O-<c)`hz>R$tQ!__Ib{y>oHS+6!cj!g_n}(zE5!cX_?`9LAB=cwRhUBY+x;4^7X=qlV&JlcQYw=JZ_)H7GEPDG?&_m;m$GoSvvZCqUOz-1^NrDku<gCod1G&rE?CBooZ>LCj;#+;@*_1B77dZ(e_&MM-;^=oD`%o3T~5k8Pr)n>CX5%J<;sCYn}qwH4{=h^?CP!a4^+d}!9Q-q4$BPBHbG1ek>e8D3xx19Bv;oB&OZ_>I3KI6eng`lrdf$1v{;i@ohfKJRX%rSUw1iH35NqIt)y8kD1ypFX1Vj;>VWS?v`v0?6`hP=T}r=w4Kxw2yHDbVp$Mu}kvc2{4BWF#M<?DSwK>K$GuF;AXk0dVx?KIK`5=2@vZx8Cg7Qn;cv(>$K2ilmn&4G;u?H1Uq7sJl09h$kX;Fso{xIow7M9b@pL7RPvqYC``er_!R}Zi*3HdQCXB?diT7YyV5q!JZDx8@2VLVPEUX?ZE0hNDcva$BsM-O->hge<1WSEe0mV48#d!ea6YGX4++qnpUa=Dnk{P@5VY!5r5BSA10J$=uy4L`Ak?1idVxshXWZ2Un1hgJcWQzI^X}k3aMTzaSgk|4D)V4>ycU&pLV>u=+mH7Y2*KI2eNCXy^I!}Q{=VSlu+=eU&I6BIGluDolHP9QeSs&W<$?UjMh(-Og2XpCFam88&(=h4(EV;_cb)^YSe-k2#erB8!U`4=;FxJ#%ij@7J;Z{gt+BG$X<}nqudCtHX*x}8Omm|z1In%X(}YWx00XQTr*2jTngQ#d_Wfc6Nd!Kf*t;Up(<yPF>t`J7e;a)!o)&;P(Vdta9#0EUDx;Prh@A~aWOih&s@v<NvS02!SiBkaqNTu?6tglQ#NMRhQEG!25LQd=wX<XSL|G%&rrVFibF)UQO>QODmqdX%GX5H%w6usU>a}f`S`R;U<Wr^#=lGw`*}q`~iu&r7!~Osk0QZG?$v}r@pt-Jd7NTNu-t^X<(_RB(75#_EYY=TL{=Se2)f=8jf@F<|melyN63DC((NZq$LyeCB%8I8c^JR@@l|*ak`52)0+^e5=E^a9>Krun;a0cjR>z`()nUTQKLyDPKMgmJi7cAUoB(PfVhgzm7Gm4Z}GsM`@cTjIVY>3fOohf;S7*(Z2mSFyry*~P%OQ)Ktq(BHzTy@U&j83fi$Q%q#dvP=EBT=hlecSVqP*N$^jmiU^Y{=2=CuSzkK}qF`Hd>;<5aU6lcs>C}*vn(7#(|jR|Mud|$mQ{rm?@==9ClcHoNhg=vXR4nXb+STo&epsC_H&S3`zBmGprmp0lFhlpYkj?a7TK3JDyW5Z~AX&mpyvDxUuiz>Ocf%*qDM5uZxVY#xdKu_Gq2GFB<Wh``PEf5dU;}ONyCvlMY+oSX(GE@WpuzRISY_^Q$;N{OP<YRNlI@F*yag+i2swQ!LYQ2Wz`Nof`WO(Arju?12PR0<^Z3x68tp0b1Lg#aoWT&@O8vlK?Rg%P%K1wG$Q80tcFS3Pl;WiR$qS6iJK&CB$LFj@Gr>x4UfEGq&#rH8L|9R7sg(HERhl#4KQanFAv{mLG38&>i{r2aW<owHH2`_!+4Qg&>2R;A@`15@3Mc(b=0K6_`jcCn)g!H<;#n0*tWV0!5iNX{(-}%R=gkqg<1q`N2_c<mmNO^|RTu1Xvy3I(5s5hLuU^<5+!~{D3{~0yy6XK>O}k%q7Fh&5OVmi>uxd1xDDLmjyrqQ^2)aZm)lGAk+m`B@#UBTEOZpvDlL`)jJi4xhZJ@`S)+MS67vZJk&09BYA4#iRCtGaf?0<Ugh%a*GHAiTKL1v8WU|!fRJHYQ<fYBLd(?y<={~uRPbE09*7Ch&G{}?yuaw~u;a292-=TJ-wVbBZ9?eRCq<LPgEk={L8Uk@Aqm<ro@&+z$tA#R4vYZE`l=_u7~@6dEe>=&vbO`@pEiQaDiGAyLaQDO*+roV&Ac6a-*GrCaC1Dp=zyh+a)4~$WqRF&h9D%~1>;hMruansNICpR`c$}vzUr&3xvTVt+*vJeD#LbIb!hUCJHySNS{syp3ZdY=q)E$vaSCbAD%S?uy42Ym{<Z;jx;iVcUX2Mbgx72DEODSaXtTRQTIU}eqQ33IUwtrY8!wlcWO3H2Y}7UxO*d;)Hq^hauW?|6ssIbr88Y7-<0SvxH>13I@s8R*A<}4NaA^L_h)Jk)st*`px6UUIFvedT<Oj@XxM$pcRk9O*Ga6Zxv8uH13+$CpAYtj6@u0ItAVF;bJ{rIg7mhM3ILI1xgs-=vXDcE{Twd^Wmk(PGH4hJ0{$|)fsJH(EY~x^TYHxxO;S-=cY!@{z5H?Q33v`ds%3Qa0&VgCf>8v-pi+6nF^0581fb-9`{fi+)A&BqlQ#Ohi2y4E4HBMEWhGL<o;IG!>CIx~iDLs8y{>3O!=pF0>VobI5Ko@F0&S8s(15pS*?;a%v{>6H0Wn04j#JoePH}sB%)evN{gnaEem8EPdq?OA@N~sf|aV$@lIMB3SoH?aHli{H;6jO8EeXP?Nicq^&;-4C*CowKe|A=oSDf|@W%&e&z)|r(*ARQpc=V2$2$-~xkl>*_)dV5eMS+YAZ7bVmS>8YLa%2>rYd!^<tc@1D|YYOzXuG|iWwIY@*>}HBH^_Kmdq(I;n?yV}z{^5wvp8KOpvN}i`2P|onCs<@S!u*^rbW-G!HN}i-`m(E#6f-tysLU2Keq4X^0n7+M8HVs>f2EB8Wc;+7jOZ1eKC(fG(GkD)?9JF(<$vOv@X|39)^s+fMUJAi+?1PPl=BUh$D|_ozMvftKbD7odTbn8Il394D@KP_#z<uTmDN_9=kN%tg<dB(5HwmJJ10r+T8afdIXRhbDHB4mrb)TjAdDoh*fAi2QLjG6gV`BqvKUe5O)?fDc(_>6kxQ8utdZ$A5s<P=@>Zrp+&}&dg(EGXb9~osTyboSwt_U+J#R8*1&YuuFRLi<#?Q1*h4V*}jvD7BFM~vasaq!Jn*iOdSK5{_>5b3vIdV@HF|KZ>(_R?~_V07_$c#--D=D{>n#aA<KPfDqe;wobp?_n!NxvXK2?ITrM-CmwMx3($1IBWUQJk{3U1jaE6$l35%6qHQY@LvEGDe43)~zV3wKs1$)}5@g8Jfn8O&gzORg};XCv~0)JP*xdTl=eQj?B=ze`aA<|G?3@>cS+x!DtfzUX}ceM%u}^=5PW&Rm(&UhNTk<2jBI+N#pG?I$`bCt8YH0`CwB%EUmaEuiIz)fAhh4?2x^t<3=Pa6$@6!$Bk#s(F>`SI&%dMjG$|{w2kLLFeb!L`^AB-13p#ij;DnC^r0LiIg}effq4LSjy5=O4Av1Z#m-{&f09}6&M&1^W9x%IGW=08b-+20Y3_cUQy?7JuUAZ0BmqJYV23G{BtSH(XtXQF3{rc(O4IH!CXVDP{A!GIU>-)Ovv%HITIN`{*yP~WL+c0GQnk87!f1X~MqVG1-IM$`BW*v-I_Vr%n))?%YA~PFpYPtzGx-`!DJgb&Ru5^4g)+i&yHMj_?w%E!<NBtl3pIoy_rY`I3&E)CY%cY7m|20kf&$bdivrzH%>12RK=(Tw3og)y3LH?N8)jHs)XhYJu9dv>%vW>>vT4d+tZedy8bZsR*8PJ@=f7=oteeYz|Ikh`3<!(*<xzyOInbTUqjjCj{;lzLulyu2ScYEI(4bt7P^o-RUqs0I?LS8r5r!)IK=LVp5&72+m=x$n5_WGWb5ns4io-mebD*1_z25Y!UtmCd)fc@VlS2mLE8oP?4=`r+ZUzHu_^B2ButxU{N!lpTH3ZHU#ZBZumta<1&`_-85;i#;yubbn*kOq<2QOJH(S8ykp4xhE{pjoc)@u|*c!bI;(ajqnZR_Pqi^nJsZ$cVlQ6Tn<(QBOo-7JFiA{UpFTI_<&gN%%>x#B!uBmwMl{r1#N8sR4GKSw6e<dw_ZaESsF>}X4wI|G7Cdc4=(pks!cw6x6{?j=C?m_ONIz1R|97ET;h3zW_DRMD`}Kdo^(*5<07UsV=;`f!KVdgwn&#s_K@^bKW)k+wbw7Isa!OBBWvAnM-IbfN+y^zG$}p)OE_t=ok`;sa)_Ybk<dbd<+jExPYmUZ?WdZR*|Gsb36oALV*$c6HdekAc;uMRW3o*UV8I`#~K=xh*NyJuWLv^_6FnT}t5*_EMBy#;=DQ>-y_LSfMAe0HKL>LCLzs2ae65;MBbb=$<`Gx4Jzf-8x_5@G<BtsW&qNx;)_S<dFz<_}(Ft!P9s9fCI7aMt*b<<NuHU`5*ruf2Pq6'
CANONICAL_HEFEI27='c${Tg&B|s;QofgWT^!>7r!K&q;J&Fv*<CaZJylIj^`dEd;lRi!h_j#G4Cq1-Z4pFaMsLP%bT_vkk&!3z1-H+aU!KUwh$o(ie7}Eu`R>Ed-hKM`-Q)H5k5Auy^X~Eb@u%N@{pqVe`|$O5Uw(N1c=h=F!-tPweD(hAr*}Vpy#DO7&pt!+3)98q71O0;0{Q0Ef(bNO7mTJ(15;q3l8F+78m%oP08P(YvbBY{LdXrHI>myGbQX&<+d?(f@rFGV8WttI_h4YQwnJ5zZx{)c8<se$QNlM2k@qJVQQB%zo3%u_&%%i|JFEJ=a|qcDTRM851swc_16g|$H^|$0oJ@ZENpwD$+@2Q0pjqq|+HPXOxLwVGPHhN=%?+?eNG=${ZR~SQSYPB!)`2BLmf4&Dc;7i&U@lA8HR$YpdzHh~jwNm#IGnC?c0rK7b#^zs9VpCt!>l>0*%4{MW;&h{PNIedV$dCXER=Ldh+uL%mDw@oawDxBLcxNw8W8$s$RUmy5H8Ev<jl7}gqUO<oQx1}?+Ge;FIJ%YgTjo^A7rFsv)on_`_l*2oR&L?RcyYPEZnOr(Qa3(iqpC;LM6OEsTQ3Z#H4!fp~2GmMeLyW$u(lf6A6>w_hJCD55t-F2MsB=n-p>!Vv^cPN>;pa!x<25o=W<CMhAoJO~g5GLmVLXCY%DdqZ|S|Nr}zicDADk+^4aLGDmmnO{9)<!|b-tE;*6vQd!?91kV@6Z)bA=&K^b?+iW_t<vZ<2;Lw662KHJE$lK@u1MOHKO1*auym^u+ZPG4?=sqIYZCx;t^a;z3`-`E>)-W;;hlJt28BFJKQy6O>5iK3=D+mYH<q$OFA;fUNWi<+#52`{<7D$#dhRA)p2my1up=8jjK@YWrT6Vl6WK86QVeU^tgdMX<bfrIJ9*?MclNqE&9*-EcM<C%ON0FniFG3g%nT3T%uQorC9nR5d3g&V)akWlrFeIN%RK?mpPMQ=82EM_Gn;`e*C!mbUuwZ6x7{z5G2VFZ$0Wpt55T(xo7|-z(imw>2Om`lmSAsWeVPl=(Mop$bgh3RE<CSVpMjIQ)f*Bph)fR;PL5iHLixkk_no;BaV3K29Osz(p2u@|H!{C)5G!-mYaVa=lCzFyFxnspuj-wMOtC-*wLO9Hq5Kg&Z@;nF6aG-|CrwAs%MuB4ZCK0i25igJADZ2@}v`oR0Q>PM;DkQP!!6vK|j4Sr=suDRtmIPkWR4~S|Be~cKFIS4GYl#rHuE0fYax@vOJ>pDL?IMk%cLw7LvIGoXuw~-JO`@%ED%kv-kxK_H*ozS7zC!wpW=fOjX%w~`WukIcTUaqp!H7?=X3+v(MkMFPRI#!EuOfnTb_K>23l)=->B)xNpQL#5HktGnAvorcjJ<^>L7XedRWtEY&!Z5NX0;<d1yr)E7*TVdQeQMvWQLb&f}E&i^yO`pJd!z4Xn#@(rurlab&4scjqFP?s0vn_AnLgr&NhTB<hTzY*U^>0X<&oJ*m%|7k0C5v9EX=goa$KaDKf*-^fH1x0W6lY6)X=UazIgYZGt&|4RV3rJBbbzp+{f41oC{c)NhgSf>Ea+2ZnD04G!$O(^?XfrXX9GH5^H&*gFZV%aK4omD+T(PO&WwtO1>p5@=6*TULKjtKCGOKAC&9>hwx(>`inMp>vf^xim__ethD@unly_XAy;^8L%3l7=K&%s`q#aq)xz^iROYi)TbXYb?ofp&>XdCS~R|3mmJnGCF(0?V?QFV1mr>)bLi5Tt+}M=`)tjkxZ;&TSO%uBSTLo>kcMG7dBZ&Q)F7jCfx>Nyp<xNP8=jhAs7v4$Of(WmgR!&(R@2Bbu(_4MEg0~uHrG;ac#&4Q9;J<J%Tq)EM^o1+77EF?9ZD+A@&r%huWXw}(cLHelnI(*(5L7ruU-i+G?Vd?3gO<t%!Z#!Tl2b@l~uD^rLPN}bgoO)7}wpR@{>1+gV*^`L?%0wsv}%5p6*r&cNs&-96_i^d@rULR#Zgcy*f_AswC7o0~x39P|~cP0WS!pDZh#YO#z^A2&1IjIt)nSh!=6C61@dO4l7Ej%4G;J^He>FT%rvxDEHp50+BZil0)VqlKhI{Dz$n#LV?w*!<FtdnJ#EqX;*N<=pqhU%nDr<PiG%cb)sPPDOklJ6(Dfs($F_-9z|RQa}4LO(c;SbB*|O?-&Q9xOs7s}HR&iAWc<WfY2UEmbgVU7*;fGUBS9(Iinf+Va5`4<>QfuGoKI4<DShh@Pg5llZ;=NiM_myjWe0=8(Ull%ErGy^hZfM8nkgYX4qVfVjx(GOqLQ{^1!tXx8bzW@3b>!7DTlNs1Sgw@ABz*(j-tjpgt4Uff)UszYY=&BLL~9C2|+6z6gdO{2{*+7@I-cvBf4%9(xD-6^DgW}AmgVx!{##KBjTY3NGoed#7A#}A?&?tYII*al<?@)?9O){0J~IMj@9zpv4ldZgDe<u{0hRDn`{~4_7rerlM#i&R2mQhZ%axfjU`61iM+fsmRM@r&4@fY1&pEDh_OsLn|O;ICOL=nT^&ViIKMV--NvST%n0^MCaeLSKfwlDjbJg}L=@63BqUETMD5wyg)?UcO0jZ%Ng5x0QA3NZ2`dRFJy_Pn1dC%~rk%vP+lk`XvkB2QP%Hc<^^l}3Q6V02g%RBKTUGQNM=@?KTS0dcBsyGGEhnUqaGNd4Ik^YAyEGL!{U5l)K21%&PP8i5Byho}s(||D_$tjOENe=<)pO~&8?NE#Ham{c0f4RBRDrg3u`4rn{Ao>Z+itru5?XTAWMLavFlB55^X{4ocJ7eZvgxeWT_lw=wsx^1>+CF34%{SfS6XhZEf~8-S~V2ZHBwn%;K&kMdu!aGW;MdF-6OE;o~zjv0=&;YiC|Z->b^*d*w=0)<JYvZVA{=_T~U+fy_k7E=ozvX3vQibm)9I;`-5-2RWQL02KCr!YL`1p4H^rMyG^spwR+SAyWIR|HJa1tO(JZpu6aQ_)i`x?t6e2^y9Svk980?M)hbK_)dZm7O<MIa_T4<&wEVSJwB}xTSp<U~8@y*Ajwo|iZUL>%9NFn<@7~&R+KVz6s1=l><EHn5dmxFIlf-Tb>x&WCs~Kb~yn=1ZFz2{sL~YWM?n1s5z%n|zFK|QGXMeWi+~R(sDHy4XxBJXoYiIVZK9$(J99xYi*7HiisC#r{b%cclov5p`?wLj)Z?ds95$+zRhB>=x*k!@mVHcRZC2YZpO=LlOLdN25*@D3LOvo-vk8WdwD9-8>>RSvFd|pj`=fQB#-^y<B4#$uhqs<W$TFpe2!|{hn2Wb>X&K}Ix^)*a<>!;cysPi*)&wlEAk=?@<xD{-{J3GTG*ak(aCyj#hemN_rmeyNvO<B*isC2?rP@fzi?J^Z9x2RfIOI@HN)wgzEamw3E;ZG-&`cA`1d(2+Z1k_DVB*v~sE1Iy0J+dn8to9vy2@X7))O%E;RZ)jjNIJc;#;F5`Ti3KCxu;>pZU~+HNg#W6R#XVkeL+o<CJAc7)FE7<G6`MN@I5e9v*DW1YI+(LAD65ld9OCi!?PCDv&VFViR>)h)pmQ#)g+~NN@p_d=AssRKUvjSdG}AX*s_XL4WZ?J$+9b@UKuy+d-`EDR*E96+9dAR)hd^QRbYBHJ&B%~t9Pv7wA0*JCRk5DvW8((xB<1NADQ#y0z|y0(5XJnDo|uUQ>@nPEUsF)tT@l5AhHJ8RJ~x#Tnad_a*-}jyHlq2z@$CyxASNSR1cpE_VgLH0J8RD6V!}vj)J~FiBOM1b3(Cx6DoOl?ki&5SHYe`*BQD<u3lGEjv(+@98$2HYjoeQC0t|5*#h-`x2Xr;SzKej1#1K!y~5G2O=vvDBom{brcg_R%n|FQsu$No=DC6n1dM8BXR)pPsy8UZ8Iu4A_hSwL@>J(cxBW1RINVv1Y`+<n0G<0{=lz;n+VzNh$otLEV<sY?wgl381>~pIiMn4eRpwCxG-bbD2A@~C8s=917mPl78F;^<GCnnTP}*v3%}i%>4yCmFot<mmHG3rVuLhXwm;;0Mqbu{7W&m6E%U;R-lN%gbt!h2Wi=74sf~t8hm~7@dC4l!cdy(+*w)cf`vW{*CVC~l?0Xs7yp!&^6|MI|N#+ksJZHSb^PCil;^VQE6h{tNN^(0ikxyUnCDdY0~b%o9kNT9^i{$)hiQzKYI*##%?;e~p*U0+mu>R;V<N-NR%#R^zL&G{CrGef8$LBE$O*J%BQBkv!>)DYo}3xt|QYLGhjh*n+Df(3Y5W=xZQ@vF{YM$P~4_cw3ey!qkP{R^HydH43yw;$g<UOm3~_~Dy(A3uFnzuo!%@%8&JAFp?}S5GC6_iukz>tBBTtN;DQ-@p9(FCMQRU;g>y^#dyx00ADa9$&xx^myHpr$qPT?H8Ya_@e%6R($^M{ik;yAFuC5a=*g#KfHPM`1yx#KYqTx^PAtl{L{a^{P@%V{Q58d`@eqshrjsemtX$l%P;@s4?q6R%U}QY<v;%Q<!^ub<L`d;@^}C6^5ai0zxmHU{_d|HKm722-lz3_'
# This source is embedded into homepage_gee.py in the reviewed Worker extension.
CANONICAL_HEFEI_CHILDREN27='c$~$2P0OxHQs#eo*N2Dr$oQ)5!0ZNQU(}+kJ~j<you)j!XqtvmXi?D_XE7pJFgT2hfnn@cMq6>F|4g4!SN;WwjJzYCI(4T~x~OfCZ$5cvMn+t5#g*@mUVioU$8Ue|`RiYQ`QXDJy?poen_qkV_VXXUeDI@}w?F*;>z5B+{=*MGefz!t_~z3ee)r91FRxxcdGqG;?|kpGkKfL}`0&FI5$(Y?K<yRd!_j5fN3Y7P4nxZvpxkBx<7p-{rpwGexF%sC(#uQ)V_JuW;AKTcsyT-A#4v`$GzvKQGE)rknnH)^xXexxKFu+N+8lsEX%4WU>jx>oaZVB(qs<H=HWwXcMABx&fz#|Z;#vuVuc<>vT!Sfe?jAh=Y4kQx82Pl4KkX7I+L&f$@cuy@raa9m&V2%eVKmJKY`qQ=v#8Ndc6~Zikkn`)pq^xiP>mL_{&G?DWi^LhpA$-bjG$Z3;o%^)Y_ZX!jkV@rik?}W)_xEf_v%y#r#D4_dYjEq=P`x_?M1tz)Ok6`K7k<fn#5(`HOT-|u9GpPh|A0n`7vph(SAKRBx-I$YKIyleSexqm|mYVh7(Jfq1|k7IM%Xh0AA-f&=G4e1nITxfeOo2ow;X*0WeqXF$VV>faY~KoT>MEfUwkUG(^3=kt6K79YNNg4glrYu58iEMqfMPMz)tt!)Z-oVb|RqVCXek$VH!ja@|wWu}34UU!<TXhjLzngGL{u6TrM-E}&z7jYs-f#)aWe-wu$Dma#=+2MjY@0g7z9@cYs1qmMrN@vAEy{`-oTFRxy{|M{EmzyAE~_c9Xx=;hPTzWee)-B1qVS1+G^{A)S>@BZswe))g@>fP`C&C9Eo@BYfm2QMhf`Kk2s>gCgq-@bfMpB7B7UOxWLCvU!!f7K&CdHvbj*Pp+9@Zr<c{RbbtdinJ?KluEU{EK&g{QutlpTB(f#ZUk44}R;Hzxb0cf8)>I{p5eY`^nF~{NnfD{qCQ<`|H1W_g{YckAM5y@BZiidiTXo-~I9b|Hr@motGc~_|?BU<{tv$DSV!S?R{uAyj(#<r~|oDtPG(LcAXa~nJ&j3-j|mI18cL4BQ7r^beD1*AKC$w0IsdIhz<-GVxt_#N%@)t12Z<ya~RN8N7lNJ3OfLxYm6FgU>!iwhf*!um3kqlqEa55_MTgmmcKiJT%ibM$Thdb<=2?IwpMM{hk(No>K7xTV>7Z))YKuq7eZi_rUOyn+Exf>m~#jE@M~@`T``WmZ!{>CQ9wGcfsRqvE2F6Nyy`$@R_faiZbX$x#gu!F;Hdi?D$$V-!F0_bq0nYD9OaYBw!cp)Q)UiE+n>$CUW11N_TDLuif|#M?UHD*PAkTc(QaeTD;1E9jw~3aQa?EcV7nwSapi)++zF2u!E0`2ZEQj8Sm8a`cVwo)XqDMyKm#Qbp}GZW-k3-oS29(g{gV#9($5Ii%R|V*uRVdC!@d>*zFD9oiJ{Sf^4;J3!9V=bU)%&reh!qL(DA)E$?wO>HS;z8+YFOH9_b+T02qB(z|MJwX=Uv+1%r8EnHcW-YJ^qrjGS!Wt~p1d5S9*2$Ln=>6>l%?{RKaSgH!N0gqlNOIz+Mikaq}>hj4ldzW1T}KCa&<fkVnTC744xIwY?{syie`$qQQW27r4K@+zGyFm_#GGzte=s5itU6D}vSgrHBq2z6pMkarMLgxXdkiuP1ui>kmh9Ctovuv(v*Y@Z|=%Y)Sc`w$2X>wpc0_9+nYs8cW;-oc#^80SeEfi<kf2<7^CR(XoR#Mb66BG45IsG4YOcTm?+qs7hJ0}Z`Euo-iQan!)IRqnP^L=3R{92e*+2gA8;pLtNnYm69BZUPzHdVwraE=U00pOecfUqdwRpA?HqKaLJ#UrLo)i4zI*$1@>cWjeP*AOVfFlE8LBMCB^1ENmYdg8ACmVBKjG$tx0@57FMLtWuX5qO%f&GSyjz;tq649+byA(^K?XTVm#MoehZDIx+`pWRS5pOWQQ(U1>9pSTmb!)RCS(Kiz!5o;$1MWd`eN8o*fUE*N{4A^>z9uzIY>qX}3R7%^j5aX=GQNS5R|nqy^NeZ(-U3dK}q-RvCAVe{P0f?%7W^09@&$}0K@iYr8etO80Ofq~`2p}y{QS|OH;;8-+*K0H*bSar(!z0Jr~**X*S9G=LbtRmQ7f@BxHqhno~T-=D|Wh3uZkG2(_#m9nGIe29zH}n<x(~7pHa5C*r0nqg+!M=*-Tpi&m^+9>vjcMjuUf|e+4M#<hAiCT)&6&Up_z*8{Ml&V{R_5HrXPO}vdXizwo6=0Hs1L<hH(ejDxyO~(@gmJ~Lv(q2n0s3(Y|&4-l0Na;kR+6btqYxlH8R2{uQG6-z+ltMYzy2?U-I<RoW#dM-kQK<)^};fSfC-z;aSKfpfOtEHqEe-a)j)B4}eltdc<;&L`uY3d!6~Vq0)N*>YHLrLDI&UfB(gQdiS%R-C)e|m13L;@qLgvz78_y)cptFCdxb!uqM8$ZWx+CcyT8Qg;tJHXj%(R3%HnPu(`~nSUKH{Hsd&mqe^#Eg3+T9)@3vi+?+}bU7?f68(j=As*7YWywh6NFBR~W12(z{ncN~iRAPG*xobI&s^}BWNi@Ai(-WW}N=g(T$vA94BSCc=^||b$VO;g6%Ak$I24i6n)s53nFy{b@4iM@9xK8lw9?ab%zXMD>fXaJr=0LLF6Y}@m{ekE|v;_`LgnuhZH!|FJ?fH8@`SQ<iYEQ(cxL_H+-wO+Kz<V6socS96ZAJwQo!N^X!alle$FPz2g&smWx{@Oh&umT)L6z<5K#4HvF|x*K=KxJMgdTZWR?3}YDIpI%hGqI_h%T#@F_feS51aRs9z#O9GNVMvWgbFZRWUGYtwZEWN9lHiiPX|Oe2>QAw#?w&X<@{~hI8ue&_uDmg#)*PiP$x>k0&n;OWc&-0@ksU9VaTzFIR{i_L!<$GZKgQPsYSeIS2Y?x=lTCWG-Z2V^nsuyjhgwyKVy9+%p8xV}M&DYc`C$bCfJQZ_0hRXGM@^0BpKk9b>K}Q$=5Wwrf|}RXVD0{?3})<SB2!s8eT4e(N$b%VlP15Ixv1>ot0?W?*h}P(put@YwauSiZ-DHkUjwW(`LV=B&heb=g!)GdYir;F-JYWXNFG2^>7LH$7-1K<+OGuH&VVHD7OE)S79)CSW*ellg_j{B*jU`E#1lya^N@K*_<-tnqdqZ49oDOhCRvr{aP=m_+(+sj}Mi5wz^{>_ktAj49cX4(u!g>tk>P;`VG^V|mcNNkcdp!89Z9D>Fc{(x3-YBC)<SCTn!YkbReMc6QRtPklwvwGJZQi$<R*gC2Q8U8N=$nj9o$IXHGpb!0j$b71$tco-(Fl4jn_77s<7%Ld<!4JX%9P&W_eU+R(`daCyw*!y<vp|^YA2tIa=Z+pzA2F!u0Jutfm9{9i-A2{X%BYohn@7eAHH-2K$54`(<r9W``hYrAfyWqaJaOgyw`WE+1juT~j&+p!o!3XO2Ks4X8(lo*NEbVq$f-$_JJ`DKE%owZDue;;`!pINLOQSnD17(7#D;Cyy8j?PqVFUuW4<;Mf^^*usz5p;ZJ)Rzj$sA6zJ|el~3NL7}$pRNlZYQITjFqi4%V(%{=Y{Or*eome41R{24RMrZ&a~Aui{%bav$!wTEl0Cw36VjVrLBRpHJ*cIEP^9Hk!Y<>$7oN51S8X$or~UUR4u&*hT?Vw7+iV{0_4r?glT0I!mHd!t3!$w(&{^*02{BYNi4fUPu6+*0<n1~tLz;VjGz(xG&(S=5PFcx=tKh&BU#m%k+nfbX4ne1<Y-;W059~Dad)4&&`7~XCVTScLtzk?%!E0tV>56-Wg6!E%r=7*24Id&(6L4VP!@wtIIv5qDiZt*Z77ngYb8Q<+Er!>3l^MlkIkOM64-DgaodAg3NQ@Noeh8zTNlDJ-!X(aY9S*xY~M$k0X|{kj@WrM3UrJl)OHL(iVMX`1NDqUYav-R?sFWL@jbyl@Qw?qiJ8ABXq|b%bX{p7+LZxltc)i_vb#zd!{#>%!)C!D1ua!{u%LI;=P|?QoWwWru0v7_LJt|h9Vow6=X|qT5H*?Zt_A<$zy0EuKmX~w|NM*hYC+nyV50m;-}!1WNM9=k*VO$7-)1%FOq7Lm-t<9mIiCyjg;tpx#JZx?<-jm*tnYdqBWhS*$0S4-TGc1;=muB#MD0xKGN^(Gl14K}K6C{rgzPx<XwqaSCQ96ui;KoW(~xLsFMCq3a}sZu<4TkMpWsoio8*%BzO3TicXUyz9f1I9jZ@ZM$tO=pNgc6WeJaW_;aT*>b4vx<GLJopUEn)!W<yOE8Oe7irhIA!IVTfb#;&H59a;D@X``Nk6HHb19@h6RBkW4Nh*w`B%~<yzAbVMt6>ycS0LaZ3TIRt*A~ANgZ%$myOhi+`_Ary_A``CmhZ~y}Q5BjD`(-A%8q=I{|1u}EU8oPVL!W_VFiYwlH$$uew1}f1X|Sr1(4owTja!mlFW8(+dxvI~tR#x7;_a(ChAkxl5wx2r%OdG>wmq7Rs<+_CK-WhqLpPs7`gD~vig&Xl*n4iY)%LbzklGBH`HOGGzG0GG@0wb6t`dh>KRArKM<?R41`mbKgCfeMi8ONUCZcF|F{YWtx<ZzcY^D{P%MtZDa>Kxm3L+KUXUDdG%@9`q3x;$bTrz?bTN@gU8%46TuF-gPTI?Zgvsg{0HA(9>i!ZiTpQH<dGK#6sI<8A>$*yAY#+>J}%p=sR!I|W97l}gxvhv1<I6Vm>nJ13J+^>yK28~&#V{XE3haQOS0}Xy6&F?Ap6Cr<~@9)X}Lu=sFNI10}?qroG4d%UK^Q7;*SA!m;qbHr|tt$1TVLd2b@Aa`qHSMkT_Ndgo*Y)0ufDek{gTDA)jC@coA9T(KRrI}v`k=Tz>9Y@N?t}LGpcKDVl^+!72fg}1-F`2HKj`L9D*J;b|DKz=C$dhg*F8seVAM|h+dW%%p!V*0zyoV|;27@-$pd?NPjw!6(F2Qm;9L(3?TOF5XMgXh;sdXI&q5zK>m>R!Bd3}B(+Ba?>16Sp1%Jnd<g}()E^Wq4S6I78jI??7q#%ki;3qN75VhJ6Vi`MZ1&=BMW^<?kgA7Y@EB8q@ZWi_G=Ma;0%_h#H_)=oqRHC>q7Jvp*CmID9>ti@NSY&Oxwn>tQYs?m_bRo@NSK~pS8m}BZwj|M#>ZnPEafb^7@HGi%sC)vZ7cZh)n`SshQ9s1C)23zJzK%CPXJcVq-=1LOvX1OjEzj|WIyUUuZ1(Nh8DdLtk;Pm`L|d(*jQJfFEO0W#llr+NM~U_o5*cJcNU@6myn1`dQ0;<?Xg0`m9k5HN_lwGJR(cO*1=;e9-~7{G{``xZ()%lKB|P+fb;ca<mCAd~e2xG13h#eL|8uVvI%tayN~C+)(!Iv%polu@r|!j82VvGh#dWLsx)+EY)nvEYvwNZ1LDY6HfV&sV9h7w^9p1fa?@r@)Pz3%n`oVj(;X#{tP%<8Lj|Y|Ht)lXvzP#6J9+aI&9q2(ddap4(C{hpl)q~pgpp88!X%D*FgG%?L>AhC~AN0Z}b@9Cx`Jh}r=$!9W(FYCnQE`3HXWy&252C1h1=T@rbr5GAq+AE#*Fh$BFDg4#>i2a$t3@#kBJc!vF{+r66l3%ca#Ryln0Yr*O`*<LlEm82dP1vPDv&_5cXdp7f)7E2#?09ish}-1sGU1gcX^s*Yo&J^X;dhYY^StyyK_Zc$#)t1IY#!4)+E}n3OUcOMr&*apKvWZDf?#XL82~5797n%gBh%^NtoGv2bJZPBI63@GkDQ88h0U_Y*K|$VH=H5Ak{N#*}jRTNk*(?19ei)E?JfJlJcI8^Bz#IG?E)$3rsVu%r26$+&0_N>ZQZWQ$v!A8%QbNR(>0;XC%UoyHBZ6w<(*33kYWlXR7NiJm%A;l_baNk_!iRvi2;5Ykh3jb=QXv;Pvgvd0bYO6}g4n*Rg9-II}cJGi{Y}N|DxJ=Kev8q}|r4*Y(v5Z`Y+6jJ+S`1j`vDMU9u)vYINhUpG%5CV?pc!-v>_6-P92u$0I^+_hJ25{o)hj-B&URZ(e3hrnLRoInMxdzU7fWlM2}{bOw9OR6JQxt3$c;z`t<SDc({uocJ=N1v5t@2!F@veDDrHMOB>L$;JWTokI|svy!_=syGY@a{F6B&$;49X2{M(Xl4seD2hfl&9MuTc~3$+82b<E{$tHSN=|5wLcMQ$xp2doSd0$VJib}k$A@TmBKQE^nn-aW=`Ad@>^H_a=hpUo#od;Iia}dHGQbFT**7QHS_9%7j%^EGU~przGt?(mZ4!@P|1^R?a?u4@qaY%c{J6Tdy0Vi%W+t_qYv<Iz8l399n9`R>j*3r8S6QB5{GSOUHuFlwjfl_;dHT?E5+pR<$LPOxVX49uiNRC&em3>>n&Vd(#qV_7;BrdPqvRmMqRjc>U{@j5<Zig#14?gL{-crTe>j8^iy8DlyBs=f8_6!IjfKMCZNjD9(eKH)0?mYyN7E>F_UZ_r8y>%*7ryjfe7S%TxK-tdL`krUC(U_D<(^d`(X<r)a4I?ONf=BFdsKeGvn3#$iV5#h0|5~LT5j7>6}EhW6js9!Ee~CmZayNE9Srd(_h?F%+HTz4Fcr-|1K~`e6?9!Q}-Wyo6TxbTPcGKu9Pv&Qh|jed!m;)vD&;|L~vbndkDpv17`1i8D&(wC!h^ugjLG-(99Zn3e##LqII`Hc<Np8ftd!Hx*CLQ22D)c=CG>8G3&V98yl4b&}h?y*@`RO9SU>z{)E`8j>a*zZX~mJWdX#kP)_AueIP<a_a+5tp^vP^8caz_sn%%UqT_^*6(iGIn}?J9FAj4d;6e@kB_9V*&jEp5fn~pZehiGjuK9+^f^RTjt8qrQ?&m@vVR2KCo=vc6&h5R-l7xSmv&7y1Yh`4E7^Z-7Go%A1vj8Qa+<i2SWY*H0E#wQeJ9+*hJn}`weut2!7iE@Rf3c~igTPcA?uMCWom*!1*4VR>+xkg**0!!yM=DA$Bk3&o(hOsFz>qb4A<YAKuQ02FIs#zZ`pzgCZ0^Vt@=r|XW!7D#Q))r#)FH`*E+59~-DmyXK0=68Neu*|_Ya+CBLg2`DG<2K##DVsaNDoVF%{_LXID0<NR&;FoFZjGmpQvvH8@2ETP&np?J~$_cbhXN)H;%D?lLB;>uE;dr|09y>#YjXll%+`s$Rx1b^w3?s8mcTt89M9ZB!eQkaieKp;UqMd=At5l;5yo+2AejfP4fnZw-xMT~C1`thrP9zxkb%?Jo0^Hj8Z(gvbrqD<L0Mxs#^GvnOG!dWEbr{S?Bj7whEmBt{(hp8%#ga6E}vY1Bzl?#`1mP-@+b$lYWIWvFPxm`mA{EEa~lGMU=3vW>Ady*Y8EZdT!^e;C3`Bf`N?qPYYPbM(NBc<oU*n@RW>KH}+r3FMs992{HFoPc89gOM*R<zFb#4+Z^w`G3z9-17=2altTHb-UtI7gu9NhAca`o*`hhlSlaO6$+D9gdc`opo_3_ZAkXRpK=@5J<X0)--FD?1%g@dDlO6sqfRXUNl?ck$$#fiW*@L>nHvP~4Ih4bzK4DO=OSPJ?7!dOr00j9B%boe_i)nJAAZ)<{RiJBP6}Zv{2!14hP8Py-|ZCA-x{0X#R<A3>vdUy7ANC_uwzA}gnd;>S!^w{huhL75Lw6IfJ?CeSvOx+OmeEKxY&s!!R1Ahb{U;!Tp>8SW{u2}eqQXU>Q3rG$<LH|3r8dSfHhdio6QRZuiIrqv@cRH>cx`oe;ML=ooi-LZf6g`B|XuIt5(RVbxP@`aOvWJa_W3yHqDlOyUQ#->Kj$_AE#VqP36@z57~V31RzC+4&1t`d}&ZIRf#sGn$ogLRw;tq-!5=zrN~EzmgL*(O6PCy-6pNdOd;!<y-_vABx3gw#NtTuVQEV{f_ijn>9<1#7vvQ+YwVK}%TfS}1T>P%=KvSmm`}%hw+F4COa)$>X{<LT!uhh|GG}&N#1mqNmSA4280qe}grqLH%wW`J&1dly-JkvwOSZr(Q{`KLhP=5w1y@JJ=yaEzx5eg7t^DO_>{*!2NpL>_PO(U7pGKrA|1!@4VvXJ?JDV6Kuo=%UgUxY5%`_`)bC%7O@d7WsdbX2&@jJtxR76=eR~L0S+HNSTtf-Sp(}q?i4p%lseVRKP6E(W2t@_C-F@|S$YjZ;CwXwUAW%<5pnQiZh5yM)b89w*=m*{OIpVj)zBt&Zx2x*5^O(EjUS1#5lK*ewYkNkIg*ImeGKE;r6(uqBHD%A^kq#*3Fj>MkR$`~Ckm02s6Wcc1w^N`Bm`HHxUoxGscLdk-*gN9;m@-lDSq4^J-YP8!{y(y-?;4*hk(9}k*(W%$Jvad5PG?x#sp6c)0viy+34+;MO4-R1B06lJT$^q1zAkYCY9pKeL>3PtF-m6Ftn$wd)^`K`xs9z6S*@Lq7pu@e@?B2_J@0Gy!s^Npi_@GEW=$CKB&iBITlZyJFxjreh4|?u<_4h$5eo&Slbm#}w`n|^eUJ!p$&mXk*2W9@fjQ^ndzkeZccu#P6e2}k2>j%SZXT2!|E3;mNZoU@5>mlXnSdqQ(^)F;3!A_fb6=)f`TS=JvUI8b_H-F)g;>9&u`qBm2d|;KMaknnN2Eaf1MrDe7KCjzl%3uADFaP=v-~IeI-z!u6`TtNTDa89_${g{PGG$HOfADWFQ$BkCyZ+sqPd|PA$=mO}`RwJ#{{+0eN8<'
# This source is embedded into homepage_gee.py in the reviewed Worker extension.
BOUNDARY_REVISION='official-tdt-20261202-v1'

def canonical_code(city_name,district=None):
    import base64,zlib
    rows=json.loads(zlib.decompress(base64.b85decode(CANONICAL_CATALOG27)))
    plain=lambda s:str(s).strip().removesuffix('市').removesuffix('省')
    matches=[]
    for province in rows:
        if not district and (city_name==province['name'] or plain(city_name)==plain(province['name'])):
            matches.append(province)
        for city in province.get('children',[]):
            if not district and plain(city_name)==plain(city['name']):matches.append(city)
            if district and (plain(city_name)==plain(city['name']) or plain(city_name)==plain(province['name'])):
                matches.extend(d for d in city.get('children',[]) if d['name']==district)
    if len(matches)>1:
        exact=[r for r in matches if r['name']==(district or city_name)]
        if len(exact)==1:matches=exact
    if len(matches)!=1:
        from fastapi import HTTPException
        raise HTTPException(422,'未找到唯一行政区，请提供完整的省、市或县区名称。')
    return str(matches[0]['code']).ljust(6,'0')


def canonical_feature(city_name,district=None):
    import base64,zlib
    from fastapi import HTTPException
    code=canonical_code(city_name,district)
    if code=='340100':feature=json.loads(zlib.decompress(base64.b85decode(CANONICAL_HEFEI27)))
    elif code.endswith('0000'):
        file=Path(__file__).resolve().parent/'home_national_boundaries.json'
        if not file.is_file():file=Path(__file__).resolve().parent/'static/geo/100000.json'
        feature=next((f for f in json.loads(file.read_text(encoding='utf-8'))['features'] if str(f['properties'].get('adcode'))==code),None)
    else:
        parent=code[:2]+'0000' if code.endswith('00') or code[:2] in ('11','12','31','50') else code[:4]+'00'
        rows=official_collection(parent,1 if code.endswith('00') and code[:2] not in ('11','12','31','50') else 0)['features']
        feature=next((f for f in rows if f.get('properties',{}).get('adcode')==code and f.get('geometry',{}).get('type') in ('Polygon','MultiPolygon')),None)
    if not feature:raise HTTPException(422,'该地区暂缺可核验的官方边界。')
    feature=json.loads(json.dumps(feature));digest=hashlib.sha256(json.dumps(feature['geometry'],sort_keys=True).encode()).hexdigest()
    feature['properties'].update(boundary_revision=BOUNDARY_REVISION,geometry_sha256=digest,source='国家地理信息公共服务平台（天地图）')
    feature['map_source']={'source_name':'国家地理信息公共服务平台（天地图）','source_url':'https://cloudcenter.tianditu.gov.cn/administrativeDivision','source_map_review_number':'GS（2026）4921号'}
    return feature,'Tianditu/official/'+code+'.json'


def paired_daynight_image(query,area,projection):
    """MOD11A1 day/night pairs from the same date and the same native pixel."""
    import ee
    from datetime import timedelta
    def prepare(raw):
        def band(value,quality):
            qc=raw.select(quality)
            good=qc.bitwiseAnd(3).eq(0).And(qc.rightShift(6).bitwiseAnd(3).lte(1))
            return raw.select(value).multiply(.02).subtract(273.15).updateMask(good)
        day=band('LST_Day_1km','QC_Day');night=band('LST_Night_1km','QC_Night')
        common=day.mask().And(night.mask())
        return ee.Image.cat([day.rename('day_c'),night.rename('night_c'),day.subtract(night).rename('difference_c')]).updateMask(common).copyProperties(raw,['system:time_start'])
    source=ee.ImageCollection(PRODUCTS['temperature']).filterDate(query.start.isoformat(),(query.end+timedelta(days=1)).isoformat()).filterBounds(area)
    pairs=source.map(prepare)
    # A masked seed preserves band names when no source images are published.
    seed=ee.Image.constant([0,0,0]).rename(['day_c','night_c','difference_c']).updateMask(ee.Image.constant(0)).setDefaultProjection(projection)
    return pairs.merge(ee.ImageCollection([seed])).mean().setDefaultProjection(projection)


def paired_evi_image(query,area,projection):
    import ee,vegetation_explorer_api as vegetation
    from datetime import timedelta
    def prepare(raw):
        selected=vegetation.selected_observation(raw,query)
        evi=raw.select('EVI').multiply(.0001).rename('EVI')
        good=raw.select('EVI').gte(-2000).And(raw.select('EVI').lte(10000)).And(selected.mask())
        return ee.Image.cat([selected.rename('NDVI'),evi]).updateMask(good).set('period_end_exclusive',vegetation.period_end(raw).millis())
    pairs=ee.ImageCollection(vegetation.DATASET).filterDate((query.start-timedelta(days=15)).isoformat(),(query.end+timedelta(days=1)).isoformat()).filterBounds(area).map(prepare).filter(ee.Filter.gt('period_end_exclusive',ee.Date(query.start.isoformat()).millis()))
    seed=ee.Image.constant([0,0]).rename(['NDVI','EVI']).updateMask(ee.Image.constant(0)).setDefaultProjection(projection)
    return pairs.merge(ee.ImageCollection([seed])).mean().setDefaultProjection(projection)


def query_overview_statistics(query):
    """Native-grid classes, subregions and optional paired daytime/nighttime LST."""
    import ee,city_boundary_api as city,temperature_explorer_api as temperature,vegetation_explorer_api as vegetation
    metric=query.metric;module=vegetation if metric=='ndvi' else temperature
    feature,filename=city.city_boundary(query.city,query.district);area=ee.Geometry(feature['geometry'])
    if metric=='ndvi':
        projection=ee.ImageCollection(vegetation.DATASET).first().select('NDVI').projection()
        image=vegetation.composite(vegetation.images(query,area),projection)
    else:
        projection=ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
        image=temperature.composite(city.images(query.start,query.end,area),projection)
    value=image.select(0);valid=ee.Image.pixelArea().updateMask(value.mask()).rename('valid_area')
    bands=[valid]
    edges=[-.2,.2,.4,.6,.8,1.000001] if metric=='ndvi' else [-100,0,10,20,30,1000]
    for index,(lower,upper) in enumerate(zip(edges,edges[1:])):
        mask=value.lt(upper) if index==0 else value.gte(lower) if index==4 else value.gte(lower).And(value.lt(upper))
        bands.append(valid.updateMask(mask).rename('class_'+str(index)))
    fields=['weighted_sum','valid_area']
    county_bands=[value.multiply(valid).rename('weighted_sum'),valid]
    paired_graph=ee.Dictionary({});paired=None
    if metric=='temperature':
        paired=paired_daynight_image(query,area,projection)
        paired_area=ee.Image.pixelArea().updateMask(paired.select('day_c').mask()).rename('paired_area')
        pair_bands=[paired_area]
        for source,target in [('day_c','day_weighted'),('night_c','night_weighted'),('difference_c','difference_weighted')]:pair_bands.append(paired.select(source).multiply(paired_area).rename(target))
        delta=paired.select('difference_c');delta_edges=[None,0,5,10,15,None];delta_bands=[]
        for i in range(5):
            mask=delta.lt(delta_edges[i+1]) if i==0 else delta.gte(delta_edges[i]) if i==4 else delta.gte(delta_edges[i]).And(delta.lt(delta_edges[i+1]))
            delta_bands.append(paired_area.updateMask(mask).rename('difference_class_'+str(i)))
        pair_stats=ee.Image.cat(pair_bands+delta_bands)
        paired_graph=pair_stats.reduceRegion(reducer=ee.Reducer.sum(),geometry=area,crs=projection,maxPixels=1e9,tileScale=4)
        fields+=['paired_area','day_weighted','night_weighted','difference_weighted'];county_bands+=pair_bands
    sums_graph=ee.Image.cat(bands).reduceRegion(reducer=ee.Reducer.sum(),geometry=area,crs=projection,maxPixels=1e9,tileScale=4)
    # A slow/missing child outline must not discard genuine full-region statistics.
    try:children=canonical_children(str(feature['properties']['adcode']))
    except (OSError,ValueError,KeyError):children=[]
    county_graph=ee.List([])
    if children:
        county_image=ee.Image.cat(county_bands).clip(area)
        table=county_image.reduceRegions(collection=ee.FeatureCollection({'type':'FeatureCollection','features':children}),reducer=ee.Reducer.sum().forEach(fields),crs=projection,tileScale=4)
        county_graph=table.toList(len(children)).map(lambda f:ee.Feature(f).toDictionary(['name','adcode']+fields))
    evi_pairs=ee.List([])
    if metric=='ndvi' and not str(feature['properties']['adcode']).endswith('00'):
        paired_evi=paired_evi_image(query,area,projection)
        evi_pairs=paired_evi.sample(region=area,projection=projection,numPixels=600,seed=7,dropNulls=True,tileScale=4,geometries=False).reduceColumns(ee.Reducer.toList(2),['NDVI','EVI']).get('list')
    raw=ee.Dictionary({'totals':sums_graph,'regions':county_graph,'daynight':paired_graph,'evi_pairs':evi_pairs}).getInfo()
    sums=raw.get('totals') or {};total=sums.get('valid_area') or 0
    classes=[{'lower':edges[i] if i else None,'upper':edges[i+1] if i<4 else None,'area_m2':sums.get('class_'+str(i)) or 0,'percent':(sums.get('class_'+str(i)) or 0)/total*100 if total else None} for i in range(5)]
    def pair_values(row):
        weight=row.get('paired_area') or 0
        return {'day_mean_c':row.get('day_weighted',0)/weight if weight else None,'night_mean_c':row.get('night_weighted',0)/weight if weight else None,'difference_c':row.get('difference_weighted',0)/weight if weight else None,'valid_area_m2':weight}
    regions=[{'name':r.get('name'),'code':str(r.get('adcode','')),'mean':r.get('weighted_sum',0)/r['valid_area'] if r.get('valid_area') else None,'valid_area_m2':r.get('valid_area') or 0,**({'daynight':pair_values(r)} if metric=='temperature' else {})} for r in raw.get('regions',[])]
    night=pair_values(raw.get('daynight') or {}) if metric=='temperature' else None
    if night is not None:
        pair_total=night['valid_area_m2'];night['classes']=[{'percent':((raw.get('daynight') or {}).get('difference_class_'+str(i)) or 0)/pair_total*100 if pair_total else None} for i in range(5)]
    return {**module.metadata(query,'overview'),'feature':feature,'boundary_file':filename,'boundary_revision':BOUNDARY_REVISION,'overview_revision':3,
            'classes':classes,'regions':regions,'valid_area_m2':total,'daynight':night,'evi_pairs':[{'ndvi':p[0],'evi':p[1]} for p in (raw.get('evi_pairs') or [])],
            'method':'Native product grid; pixelArea weighted valid classes and child-region means; original QC and observation dates',
            'daynight_method':'MOD11A1 LST_Day_1km/QC_Day and LST_Night_1km/QC_Night; QA bits 0-1 = 0, error bits 6-7 <= 1; same-date same-pixel common mask, native grid, pixelArea weighted period means; difference is paired day minus night (not maximum minus minimum)' if metric=='temperature' else None}


def canonical_children(code):
    import base64,zlib
    if code=='340100':return json.loads(zlib.decompress(base64.b85decode(CANONICAL_HEFEI_CHILDREN27)))['features']
    if not code.endswith('00'):return []
    data=official_collection(code,1 if code.endswith('0000') and code[:2] not in ('11','12','31','50') else 0)
    return [f for f in data['features'] if f.get('geometry',{}).get('type') in ('Polygon','MultiPolygon')]


def register_home_api(app, check_token, run_gee, download_map):
    # Existing region/point endpoints reference these modules at call time.
    # Keep scientific calculations unchanged; align ONLY their PNG visualization.
    import city_boundary_api
    import vegetation_explorer_api
    import temperature_explorer_api
    city_boundary_api.city_boundary=canonical_feature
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

OFFICIAL_NAMES29='c$|&B*-~Ol*uQxz9p7;ulsHsX-&#jUh!dg+I06FBV^xVv%A{~JtOeXf$2%qYOLYIg9Toe)2UxjseCPas|7U4+?Faw&KmX7F^*`h8OLUMO_xo}EFxqZJN13Sn`9J^n|3#l#TCz_?nZmgLFY0d0$<mJ{`F<t3%to2MPZC6?_oGF!N+hmSXT?@P*5udfQLY}4pF}2?t+@0WH5vi@#XtDgi9727`AuY2c#7`Yaq|-461P3x9WDIe61RP}ejar$0<z5Hx<Brv1G2)uR?I}b;H{SUeWSa_XuBN{e&2X~J-$2%2)}RCYfbB&fbh#kuRG)ZVL<q0qrrRB-|<Mojo;mK+`jk5FJa?H0}ibw!hH}oTQs;xxDVoHiv|}7_d#?}h(6W>B4gfcMVUfCxDO`%oA~-3$&${^%DDR(5N`GKel)8d1w>lizNbbY;Z{eP!gN><h>YCJL)_gCh>TpV8dV1Yk&zob(X2ZQe^3UmmgM&Z!h<)fmg2WgKzQ(`$Co(emTmB)>n4@toGb~MT(+Xxd(_|ZMwXz=;nPu6^Jgj%dEe`M9KU5ZN@w-xAR7>VrE&jsR!UDU!>{pMO>a*Zzb0>0Na7~2Y=b-NjpA0&JYAMo!-el8mgbF!vLm0!lzh33YUcsrSDIdDqLX|;Wa1^?qSsMC_+@8*i?fZxfXGhMX~eD1fXJJ^T};kXNS0;%3Rm$(G9a?}dM(<3knrF|+naGc7Z85a>DwFr`IoGSVR=^G!FljYx~8;G6AOvVgR}a$mj{y2{o*7~4MQTkdgm3_7ZGV#=M`5t5!n@TchSy!KxBP=tmE!OMCMz!zW5v-f^oMVzdr<ohafKZqKD1NNf%*4UUu+6Kj?Q|LT1Rgmml|E0>X`$j*_%cknp1>+4SV3jzk7xmVApcXV`Tz5YthT79<kawqS^sb%j4Z(5z~f11NjlTPN<m!pknpSVWBmZ8O{0waYpjnL@nV#tn*~>}z}HQ7wr?7T>ITG#i%U!F627O;dm3<^W!QIU#K-W@dwIK=f?5nGH)oR^%mT8?Up?F1+E2?qM6jkxzu*aNI4Uq(DTTb9aEJEfIdVs8x?z^>7bckqI~5xF7ef10rj_-i>;}56Z4H?zZEP7QT|sw%t69H4-Nb<PQQOUH=|_K_s7B+&fleSD9_##<3z>%B*`GZcr<_rSwL$){uxy^RP23y$6I}WA=i3(8{tL6Xj-f_=H4efBf<g&hb?n<Qp0=Bq}Iw%{KjGo{04C=z5XJnjH-2HIc|59~4NY0U}d#+-=jj;<tKL#xdI29(RiYk#W4t(X2qiEts9}MD@pjh=5j0(w>V%1hmf6tcUx_s-6*Nby|=}^o$rqHQcvWZ9rQKZIc0wo^Z;n%4o*j?Zt;kcXr$1Mz<;hO5Iuei^KLy<--#FnorhLrx;b~Fh;`Pnf$$&Jo@q>5gxW_wi!3B0>bk@9$bgwz?v@1?)G&5Fd)*=!+c!FCA+4A!utgg|4r9qsAt7WxIWfoVbaTNhu;xFFOV$OWCoD@Pz--c8dmFtb8t;(!23nq4}MK%KwK%)DnKGLpq3_y4T-#F@i_Ri%z$!pp<yxurdK$V)|UCzXV?9OPFa>$KRBPI!Z(q(FK^+Wb!&JZg@@dl%p~gH1tJr<mX6Aw0g=)ATb$e+M*RZ7pDMn5T#;OyyA7bs+v|JOYltj=BNzWvIi+?>hdL6~Sof!Uji~$*KowO|(e_h7WFE9rle-TjvP)6hGq~P=>Mqsq(8@w0!`l1|=gv<(ZR+Qwt|E~IcY@;bPZfP>dRzuXR@?e|c%=Q*sk^=&SMLL2V;*jJKV|Ap-|oVN@JrR5^e7s3VB~(u$VIsfYKlapYjPQqp^(Tt>DA-({xp9dz2w7_|Cb0h`ao!kj>UGHws|B@Vhh&Aulc!<ISYt0Zq$<B3Q)gvOR0TEm)ZaLl$<f;c2w!>r;bWd?(Un9>n`4Fk+S9Y>2FgmAH%ixTi3~=F8Es|{ZT%Y9)D|BHt|IKE&WKkI{sP3r%JSqGwQc?FA1-><NlWJos?NKK_U}+W0NFTB)U}<Cg-()NH^x&G^3D+fS(DzAX7bhxs0oaQTgKQ?*6S?U28A8Yh$O%RyQ6DNYX$eLfBwy_GddFy1HAl0{j};<+wG2y{Nhu5O*^C18H{Yhc1=g2#s&cOFwkBm;1p2U;3ekX1z-W5+t&`9#{xK;^bUh;7dPL&OJ*lK1YV*?lH=4eAl~6KUBl2bb~3o^h0~Mn+`-0GGX%MxW1-iABi3Zn}K+-q-L&YXFagUEU6tLzPOD(`p~u|RexR{0?WaYvrs%Nen<N7{yjL9m(+Ga-GsZ$lG-lf)9tW#)pkKvQv9<V%0;%*0#P}x)4=XraaO}dV|qXG3{NX&c#7`+&?(`6M=eNEJx7P~ywixt`W$6ZWG5m`uIA_rZN3Ch=0yE$dXSE)e*(y>blgqFm$~>Nc%WFA;?h2yia>Pyy4%svKQD>MPE~A?a)U%=>aEG<0}|a_b9dwZ9dw47QApRzAW<{rS$%qN3vElNnX=cy`ACH430Zx2b^{{fd;bt;>dKFVD(%JA?60rc5Ruh>_dGjI1;lm;GL0eO7EF?Fs3#E-jqvRdB@iMaJa-<bc|K9w2K6-@N<^e>K?kT+1JCc3AIoAdoNeympXJr5Bf%s{M6{6d2K?E~5T_&Bas2kEu_6Av2>Vx!4dd=!w0#~BSqP2S$!RGdvUWc&!WUF~!t{PCy12!*=}ypVktmKtB=kWR7d8<&_HN(F0)#|1gVRy;f}^z}$6oyMfI8)h*&E_!GWfHe_{nhKRpBQc_%aLKsS1Di_Nyj5BvCaZVyiNIN7c_~rMIY44T#Lh)+db_5IsNs7HMwy4O7K6uAGEhp(?IKf>y8DdD@yaeS_J`k2RfujmE5q@3W?BuYVH!S*6(4B<mlHD^7P>Ump*W&@feX;?h33@Q_H8A9hd#AR^DX`-8rvl^;KK2p)DOcSC4_sU@9<xVjk-`L&}=I5kZzDW2fLMntCb>u8aPwd)?InJORD%gOtIh@h5yBR2>T>9p}+fBbO>U85?-bd(RLrm7f|az5_)ir$K83FB^i0(uz{l{!+imm?9Gt}uwsDglw5^r?elED>|TOa|qEh`(at&$7%fZo?zXl!Uun@MqCId#zc?*J@UN{E{_3-K&M`Oce-{0N;WhGc!;NU5hKGT12BkxSCY8Akz0$@D)=aqS`raf_@8BhZy%y$bN`K)QACgzUmN@UNUNx0-|D7lB6*tvYA#(<Pkxl^YVi1Q%FR~@1I1kPXUpRZr(&qJb_e=piT?M?6>Tvq~U`yN<=y>nG3gbRX0c!!wt<81Ts)Jh5?aZt3RS?b!F*??g8ay+=P{G3c_Uc5ljzL5T^HA^c*Cz2ekjhZP<pLf{?ol{;bBfG#apph?w|R3)YO&8}hJgF8z@Hr;`jc!j+{Ts>a<tE)qE$&S8!%{gBQlAHY#2AoA)*Fpf(<)Y8@%qD6JZ)R*z_b@uGXQV@}2u5u787*k)O{Aqjx`@g9#lZOFqfBra{kb9O2j#E=oNLmfX(S%%3y6Mj<<%EBht?IHxqBj!RsxDjc{YOA#x55Qs>PdXo3&&Rds^jiUa8xX*UzJ`X2TOm+B=VOkS-qgUbhl~@>DT6D)hRnW+hRyj#dF@Ht4`}V{D_V+@!Rtx-GiSnRr0KkLIM%#*YX9$*C3HyDw{?(I1#bPzLh7Rr$}^@tX$3pMQTLnAuberF6~GcqwRhA|GaMq+HoCU6ymFosD2V~=On1JcMzeB_{#%|TdPjh$!w#^gNPoF6|@!+Q6u%vZ1ZzGz>ZO;G1-j3^+!ZZK$op}KOYd8cBRj8|8Tao5gnYPvass>%DpOWmq5Z^&9$IcO<^kcaUv3tEnql|>L-)W(`jZSE@q=zdYU|m^1JXWs`QL|88UA9{WSOHM*Ev_ZwQT3)rTOs!->e+>}BZrK2d#!Osp;6<3>a_js8v8x2owx+nW^gvH)djREG=1)XdSWnVdWxM)eaC<NX(3F#)non?*2VRq;_6biDaeFABJo5|JZhdw)DwkGA)x+r!|SG9O0CNxD2q_W~$~#@TvwmRfAB`e`_B1)ix#_vu;ONW*u`!?}Jw9s14+BGTX1G0=Ca_RL}DVKVv{cVF<w_3Xt@Mfq&-De1?Lby7zBW~-tU^^eCN*!QX^MfbaL`6D2rsHU?tszLXe7F9WjFAB5GmuUY8-dS}iT7~tK=<Yl|dkwg43)4+s1|(vBj;Pb7fdweNH60G){dCwS)2mWDvatnFgz>En*%+hrLBLml2T(S?>dWi|yHA~i<6b7JT?a(AnvcC%>X7=WT?TGms>6@*$HTN;rGD~z$P~D@PQ0Hc==X#9s?yo%TYCE1U*K*<P7iMJvC>J??B8gwJRJ@v#}Cw-XV=_eYH$s{VLeB4r+EM6M_lK1pSknC{vq*=ly;*|JF1^dOE`ViCq)OS@o=Y5{SZD9>=&x{kyoVMoTYrj8$nq|=~A@4Pa+dS>(pqw9yM^n{#1|S4G&cAZqg6GEK}sFhsNhsQ#Yx>pAT{8EF5T6I!Q_oPDoQa$xz^X<A}(6+_q8pAtLHfFC!}?oad@~Iv(ycs({YFAM7!zhRRY1q3V3J8n)}v>t)p4gjZF~k7CpyylB;Feh0_XH(&E3BC9%chAI&e*(pv*fCz|eciU~0*NMn>mr92_yDERw>f>D=;}&hPLHC(62|pEfqB)j=-wJz6PnmL=+>%+`a#X7uck5)J^*S+OvetGxs--98OP?&wyMIwaO{gq3D~_m55ZbqzPyuLu#C-Ms2^E8aPX+IvP?1Qsr(l~-m>Ky`l4M?Q2oiRLo?N>_1>SE}->;vUjxN4<KRsyW`(JT0B#vk?7GX3JdU#Ivb5Z?cQLIkr5jy9%?<DjfrEuk5W|F&_JnsZzMM6*1>HX+GJ|gq$?$3Cz6TS8WsD|73*<dRmYPh|foxV>>p9ocEdAXe)R|6ue?(Tg2;hREM6S|UT#Sxu8XIn51x>y|yyUHBCjt5<(3wL%?jo-49z6TR7*?@$oT5|4oN>DVvnoV{=dt;LLDvX_p2CMJF=E_6^1s@?0go$Vv=c(xNFd$+eI_8K_AR3aspQD(Q#%loeC_e=8oryJ%;xYX=a)#>h$;RzJ0TJbJ_(^78ATCM-e1=R!j&7Ys{bMA0VxHAWJ@xx_?!lUlE&`&5)(a>DOw<@OikkScs?%x6Snd{~bl~KqIPRa4Ujm_YU}2k#%nRR?*_1-}7ZZ74sYb_<?~o*@GRx_R)GEI}G=_I_{6M)OesB>(?cgmq=M!X9k|lF-09z{)Sr5m_aH^?d_r-)##cuL<KkQ(2ctr=B3q%jmTpe8NOr+J#zftq~>#!2~lum@V4j9H0OQuZ5d*?I&NX+U%LBoD)T#RldZZ`uW<5DS;#}|k?^RD|~Lm{H}ENOw?YE><1_0)#nzMJZp9Kmq;?WfFZRrwe9|G;~i*Ghu*{g!E%YTW+=P6H<D0m&|YN5qhW!gTK+5`9l@!T0UdcfLLz555T|N-ViZ%x;h7o&PqfeyO7GKVQ|aIP(he(@f-TGOv(PLPW)_+UMk?`+aLnqNz~4I<!V308?y{^oc4-Bx?FLQ6?G<b{AcHx(^eX>#0n*<^R-`bN2^=gNc|M^$-k@Ow?k83re*NdWdhxVWRSC0R*?ilJh&|?;$9Wi3Y}&qVxeYOhemfcj#^eME0-d_N?&{Rdx~TakQSC4tq#+b1R>PJ*uvp=<bnhYuBDPC$VIb{j6A_b%w+lu7d4X1I6OAI)$kt(X;nYcwYb36eJE(ro26XdPWR(!jW|n2{rHAP&odeyyRycoIeT9a?~?5kS@$wGAVrqQ_Z5OD3+-LhtkpyeZyLA{Bao&O?o*d2fQEdLU2AqUogCmpcy~7h0t~#)Z{C*&~Llth?R@9hLBh|C7l;|;JV-^34QcaEEt;P6t_Q+SZGBtSVokDs0SUrvfmC<N{-)y`Lks5f&{Ds(czX~gXfqlYD9sSNL+$ud5A=lr|O&0_FHgvFC}zUe5^yPQ-b^tKfF9vB(7_N31jE|uoRqcOL}(euldc>c$H{?LD)=Iz=kPS!T*^4OM1dnCgJ@Pw%PXJ3`KJI#0<%Yf2Vs7kc7lg%t@n*;E1C@8+}zsPhw(eqSOc=s)G*hNwD-AZua9rp9T<!zS1`5b<Eo~PkYU$;|niylGNmRtWVM3=Umz=$?1OH6qDt7WNtuKzDj6jqLEpdS@Jj_>dhZP)Ho55b)#Hn;nzgaCFcdK$b`9kqMZr~eu*FE@p{;auYB2_h`i6R6K`GxM6D<P#@zuf*Mw6ExKjh-a=$iwwTXzE3ZMA0y2PiuJvtSE$WBOkeuHZyx>D+0@c0tZg<QTw*_?>VOAnM7h(tDw-6PTwkcb3+n+HQ-B4Ls~8E$$ZNqi~KCp<|Xb%2D+nY($SA@bixrFJqQub+P-S0#Sf%FSiK@sLP37toLs1CU5Nhb3ILM4Z3@QeMI&aL&i}w^ky~m_PIkafyWI6oGU|CeANd^kp$3%kxDOH~iBxVdAm=AUw+4aB0Z!WTIJIEpTWOQHAG*PZ$u&2+oa_o*OxlFu9rp0yr&*n5G{#d`$(L#wCQK5^<Uhxz_yVsY7E{J&S6ofXHk*9g(r8Qk^v`Ur!DvbhoKNep4-UjGh@1jUG>iFQIOQD1AWIIr4TE;<MN94;=c2OGAf~nuzXZ!*I_s3x4{2{8@sQ{hD`tu-B^u9k*+ceoRDX%xP-+hR;zWI<2jT9VFU<c8%r|JjV&i!K6s&Vv7dv(_t?hlFo(yLFvT7JMCZi6Y66gjtBn&B7)}WL$Hn#dYDdf&EP0YXb9?TSR#uG5;1ijWoQEcqD!Um2SWXsSYQr{Pp&}0Y;Z^$eB;tPX<dy1F@whgU*?$CC`cZYpJqO2MC5QfD4-F^RWG3P^v>6|T^Rz(a@qCwURQ>IraDZHc^QI-5~WZekx@GQpmPC<vm%2aK*aKp7Kl#vVU>Q(?>#fio%N`C0TPW<!|vAL8gVBDM4V%lr^Sbe;duQVcR*LSfF`3~1%Zgl2lex4<gWo&IDp(zUH>q3g#%`v`PpY)T_4Ep*om87R5TNL+Mo~VMoeVDkCU^L{eZ}pTHK(2{XYRzcMkcns2!L6fJ;Q*&5(2-I0Rjhf%s;7mdel$=Xpr+gSxr!#E0%n%tsuyw|OaoRvq%?n26!|q=-kDD@72!W~j;r5*fg4wi5!;D7Wo>k~oma_O@RE4-65NplThIpj;_}S@&9O5k8SY?OsPaUhXav*|m}w#KS}r=-Mb46Iu17AtW-Qm)Ql~n4lys_6G}((jn?zhuxsc5V@g2lqDh?@#_vA@bh8?y*t{NkjQuPhbXtZVg*s>o&<Cxu3%2kYReyBCtpA`kFc`%9hoHC?FFKigM1aTN|}hpKDejN*(WNxkscyOe*b078d^UKAEnY;)O<lX*Cp*o<ub+jfd(_r+YiEyi0Js0ccyJGR+NbfzWdYqUO-e=tKu={GWuut@8M3ULLHs#eXoQH6VY+=PqdGey)Y|=PNPrV1w?e4+Vgbtn(Lwfl%?Lk2@g0;h1aYhAUcX0DadJHA}!oVK^g`VS%Mb@QhbnTI9DaApNv0VC+Xhzf}BgL9)IkioU#1lr<6Myf9y?$xOM-Oa!2Is9O2IJQ)^Y__M`hxBs!?Y^z`5_wm@H{aTgbS4}eR6CSB2wL}g-Wh?5$oj52h!BAO>iR%Onm4k4?Ih{in~C!;;z65<k<$DggZ@&w^d441#z9Mp^(r4Oc~azM<XJiEny{q;r46aCqo0$AgQi3Dw2W8fweIq4dA5Mn|^?JD^UY7Rtncg&zok%$b@-uZOoI~-i1@wmGg<+#WNLg&E&pM%Raru58UTTm17G_&=^X<*SL`<v13v;S6R<(;Ij$K77=VrJ;2jSDwjGxSojS`o&=484=x2E_I<S^ZLzcFD0E><BWSGvp5Lr+fc`Zd&@Gz5CV)&a0&#YO$$dZ6PMI&phwMx3GmT{rKh1k(w7&o^aW+v%z850t+|aZIGJnzmf{Lv-LfaMEqA$0XKRnMfo-oXN(M6tyU|NFxmA?Nf*dvIsJVOhfpQZ$>1IpB_igR3D&e(ljBM`y7yv&n5dhq4zZ_9<bA70l#Pi*LoL~CfJEihEQI7UQET8mjS>*;qgtBcd*OYgkER<bbnX$cc|uVg9!Xftp_C%5rAa5Rz(Jh&DcWiLaTN@H!j%8Rk4e_cL1H4^bbSJcDz7$O_IuzaTXvNrDUjvOtJ%OrI&hee8>xV-x|(*$fLP`ZtTiT@5M7&<)&n9X+e$r%C?KM#!_}vSwyEw{c%zDPNKE8_or;OPPccoIs7N$z_JPb`e)I=Jd8HJ)B#~&s^bqVbOtik>(L%!$GV=FnlA?gfSr@fau(d5a`+3~BobKo5TK%%KpGOB+5R{4R5ZNvAulc`bsSb}1ai<m#Iiv^u*+xGg(gz>Mlt=<Zs|3D1;NUqcd3<#?t6T&`WWVwgg&p_;C_}T);oNey9;5A-D8CyJ8HoNP)EQ!8C4l0NcQh?K`*~crnw?xj*Qq*7e}(}kBFFdU)dJCO7(7Aj0Tbzln<Qw)Oswu7ZOA~>?A5rWlvQY()#$0v#^DpQg%9)KPiB(%X7E%mq%4hLDIjuYwuf;8Tdh$qq_75ku&itHxUxXZV(nQ&_|KZNSPuRy6SR5*Sz$!x0aDEkd`GnrZ?wX<H*;XOyGShcKAdT)4$h7)!yePP7~Ufa0kM)3AU`s3aZ%NP==<~^!E?Fn?DZ7J7PMNmw`nO$$^ZVZnd+8rLogZ>v9Xl9U=L#=wz|hddK41T4DxKS2BJq{w>#PK4t*wxdBG<LE@5bCMxewpQRU#zcyJ8FbisoHIU0a`T^g8)902VU$=FD&oDBpt5K%q#VFPRvL`?dAh0~phyzIlq<a|FMdYp7Xo?3Rc{^{sq+&>IENaJM$Li4n`RT$dAM9L+;-ID1Xi1P(OSRE6o-;m5eDF`N7SRw<8%d#{0(}@whl4?{+{1&K26?ba1iviKK(%mLE44jYz<p<k;pg;)`tIT)_avKpbu}#X2Nu?AJr$P2SKh<)=G$ATs<ohs~sMPxsZsw{6P0D#l*JUz~V#Nc^bfDvdu+<s^BgKmYqG}H71W4pL^(_cbU}C5D!kfB)FR1yr%t5}~g7m*&n{kQBy%804@ZQI%U>k*CV<6$ijxFpROH3xA%rCY;#Hs`QiH4r`!^BF<%{FR4T+~1cv<@aZa{mHpWXa@|cMf1fq6?)L4Udpmzx9Ic+2yaM|3SG2ChB^)r{aP>F@d915Bu62_HUiAugziqw+OKtOk^HBR-!AIZ%$Jo4c^ndn3x+g>^IX?TCDi{#Kel)hzjN+QBeflFGSR3QyWbif05XUk6FY_v;~DlqGtL6MPJX!ydw7-db^gLw=1r`U|%~|7gdUZR?mxW?>C~G?SNRi0PY9Q)kP~9*228vcK#8CA?NBEf0n3uNTlChG2(=Yr6%Df>s(z#{0KfKD#SFRYhO?xUz6IW@{w<)WFmrerv*AQ5k2h&eJBUGJTFpROUA96fH*rz*%vS89wX{BUyPc&i!uesL?)ufw$l{UY-b|#dJF3UF_G1HpN4{wM6@1xgN1zmO|4Q=Es49bbIOo2{Lz<2h)9oa??SlpvUAr^I$kgnO)T#P>&Llk$eHEmA2X2y`uH{M19R83FDUUFh_0V{mo#7heU|l2do5gZL`1CEKR`i%h*k(lQBh?i;@oZ3AuybX8q*FhP<U|uopCQu{sAO@)S6FBpf9FzubO*)4hrEqRk3~YxDFxkMD%nna(;~8YIDKAbx1@2G7r!9Ep|*SIGtL6L=C8Us)OMZ3w7^dATSg4WVOK@%f#IB@!JU!eV<_mJT6RJ1c+Z(f{82d>IZTyJ73IXz(u_MwwW*HePJK9!1c>lC=bfSs&q|DxK7Ona#n|^LL%xLeC@{PUeE#)Y4zJ)*l!lBo;oBSHWKO4XH08gVoDmg%ZRv&fe?GnM8)z4a5^*5V&PbKoQR#y^>C-qc=d5FO?iVzEP(^%5F&1E_i<OY829U&uy-s%=khh|1B-FLz6nn=tH9drhP$PvvGP45zSKFdz)CB)i^Q2XP!n|CiRtbaM5T@MaOX4EL}*x?dmoyOu+<iQ{<aslV1IM9Jad7R=A07o-BHjxP9h#`Ma}1ch;yV9t_3UNGw!BI7ljt+YP@@f3QJ66{R~P`1J<@l(R9lAVWLc2QZpESofm`dPRPOzYx4ED`w3M#nP}2_6D53Ci*r^zf}0qah$Zr)gzDzpSCQNZR=xQu;wsmNLE>sG`WeMc<TUH=P&N$`SBtZjoSZhlaIDg&)T1~oK^?^9c>&H^IvRd@a^}1MXMT6O;W=ZO$Xg%2<9sEeiEDY3@`%W6sjQ>SNHsLoLxU0cL@cTf<LsHJUxEv4BawB!!3DOFsLv#iJKDUuX6FV^HdkG9x>s2wdg3tgTdhGqv+fnHB_d*W`q*C}>I~=&<EC%EcU3$my(EON64AAEP$139e;+fk7Ouu!FOhE9)x(^gXQIoifVg1Y7c5N2P&)NI6AqpUZ4bTi2R7Vnsht|>BS6#@w!TgdT)*L}LXG=@kB5j>H|j$v(PdXslWa787$p-6qvS|luLT+`L#vrCHS+aRS8sD#zlmz^6qt)pLuUR)+yBDOa8);p3t!XSI(3Kp9uf6(<7Bm%=I4K5swYDkjy>M{{pV;h;H><#NHh-NoLrDVv~8cq@w->8l!?k{fANeVVilg?&sN-$d@nc_7PDNfgk7T|71?itCaXv_+1y<qI)g@O5;Xi4n0Rztp+(`hK<n$11;6I2j6}4&N*Wc=70cy=7zp~a>X;W7xP!Z@kMui!d=C@NVabMT-@-QT9;c5RNX*tyfvYTtXbY%NzHdWwwH>27P83C=y59&wz?o=FXF1#%t-PaL!v;k6nCrm8IIq_D$*vNQnEXMq!~&6-)_6rn(uyyC;3RO_Z$qxW3Ph*Ji*GJ<wFRkCCw7{NC9?s%y~!k#`y|RSu2^0?NTMV)FP4|zp5$THxOBIJ!nE$&yIiq6iqr&&+EvAiwx8m=qkw4OE=R#2k#SDl1+&w|LQp+sFT9e8rqyJrOukPn+O`<T=S1YhxZzTQ{`;6^@8$sY4I*0L<^W335plIoAzYM6!b_+{B1^hhK~0{>nrp!x5-rYinwdSoiSAhg!!dQWqEjg8u2@3d<cg&l|2cY;k&O)htp16&$x%qm6bOH|2+8div@Z~m{!bkS+ZI)9<7eNVE)u;aEj-w$WD5UU<p8dGV&amQ{AxB#WHeKUP?nU5j7){kE}vMsct3Dv5|JLO2fEwJl5O|z*Wrw|n8YJabwnboZTERP^j)wkOO}(;xC&dK8uYaN1{VYoacN1@6t+Om0?OXPlYPlbT2+t2R=ZQ;HrP9t?D~<~ZMdc^!(=lX9C=Gxj45uxroLq5e+SQtUl4OzAp^yZh*%&{67IrbVlERjk-DOmlZRY1=z9u;t7S<9I@(pST=3e@t61jhcucw~mgGf+gTPg>q*AAK-=w(e0ys+hxDbe#!HBBx0@02xe2$0S{RT`d4Hb_`SMZWDmB8riN?pzhpJ=k0*SV~B$uoh(<(PcFAW>uELk>-f^V*o%2Rf>d$n;pRV(5)4a!Dra=3_uaknNp8&I}Qih{`(<hs#8T#Z1`OYN(!!PC{bpNOp%ralh4GdH(E8@Ev)d_qT9{s4g-+zyj(_BtY?TJ!*`Qs7x>j3^}f}C0+DU^cShCQ916WNg4NlO|=8cJIUg6tg=WkSiY_<CHafre5u40rQ`q(UzD2{rM!DYgM=$b8P)F=pQD#t>_FXVCT845xyTiwB*#cdT(NFEmRyNSI>m!kZwFSBD{%O|W7(M9I=aP)Xl-W}O_6Bv{WQ7{UA0S!WCC$&UZJuU=nbwyC9THdeL$o~hn;W~w2T&2UIg*b6|S6IwkG?&dzXj^S|v6CAaU7fL64eN^${GIuE6DVuMqa=JY#_BMj(+LX^7VYGqK1=nhHQnFF%}Bd`E(-co~1RDAWOotj5<|I0{zIQj$xM*eyzwj*7(gL=*yvh*9N$s^J2$K-7Z*WKc6vhu=Fo7G2Ft3KIka*1X!~H5Lb8qAu<S6hd58%V--5jWaPLU^o*sn;<?Jg>PzU0UK`=_6YBzv+Cs`y5nm92<??7$G$Dp6^$gDPxCn-7A!yc^nI8_mfgbljVi8?Bu$^jIyBtMMRxbdD~v?C;RWwFV<JAx5#L|}M7N%gRyeG78$c}?3Mpz~pPq6>M!(fo)TMF}PGGa6=kCHy)@njFa;SIAYeK$q@GuhDvJamYi5#|<MY!96h&%4XEkW=2nmpuYAO7LA=Eu|e7b-2UdGWL~f&K5exPicyNyHNM7m3x*9`_HYbzdS|Gr3C&YcG7$-AhF03K9_%`Zv>hCm#6jhBa4_T$(@cCL-qILnjsy*@H%9Nb6c&a}lzo*J#**8cGaR8|JJOzY!`-O>#ky?3$JCj^AojJ|7;Xp7mZH=j)mifAR<DHzlHaKpGPHiD(2_uZX(!nweFn*(MnV{T7&z)7^`&3IS0|;sb6&Yfk*>Rq>!AB5yjvbXX=D6Tz3UAkpdw?fBY{d{}eh58dXA{ifp2cvQpKG9q?Zk4LqDxWgI_10oVEz4;kV9}|CiXOJjEM8%)a7u>$rO#GP~UW9AOyyV*rn*E^O5j6J*ZqjQ`YC5Y!IRYjcPguqH?=@$*-QA&(X}@_^7`s;|4Z{C5cgfIhxGYs-pwOLQ(wm#Q{f2JcH5c;v#_B2(*`WSjP1{~&6(&y3>30GmtM!dW0f|oF(KR}Ph?wz|`VEOW<R^Q*fXG(dPKEo0CF|AFXjCJj7cQUUmQO@;qn{RtPM=y5N(VEMEuo)XBszWCq=6&RIxXkn1pX=afJCnYa;_t>YYgxZT{Br?a(F@38yGnkoPz$8HD}z;vz;7?>V7Qq`y;2~0$<CCvr5GU{WZUB=8(^)!-cPcMAW)Q4V;L}H|RA3;x>z5?pVletB#Tu5s~bZ8<5J##9g<$&}uE`pQiH~h?d5!ci{?UB6>9RPbtAG*b<yHQ-NeyCL+z;u=UyRREr9@$J?5j=oyfje&WP(SETO2{e4VSUBY5KOjcdd80-eS-sre8`#478icN>xqDnLI(<Ri8Vq!6(!IX2+y?c0}GZPn22r=?REY^h1TOdxj2o{Pt4e0JWoC+?M;h+%oj`<B}gBie?W=WYO3t+#^?<A^_s{@ItnZX%tcM?tCwibwPJ-tz|S<K@f_Gb6*&~GLMj;@1Q<vbTX_QNBQH|>q+Ye3W_mgQ6$Xn~r<j<*+yEY+t!bejkg>79>#w51Y}#PH8ju<+e=q+5-}@7R@|Q4cm4yYDA@?xP`Z&G}A-d|mLo-+p>mn2x&@PvZXRB6Z)gxRnx-EiSt=?t1k`m`GoDH!#tKh-`6>c}iMGqUNAy^iTYBb>6Z&sP_=D;!b2rM50B3uP_ORh#CyDDBls0DB^5mx>pH^%-*A$g%;>4p$JWX6o|-ZpK=LKpO`nQdIU8BnP?Q(29&>MVm*rSxIdjSlVY370g+#8Z=jq{MC8?K7LBGv<b5s|dPnb0jSgDTjh~zI)0INm<hqpbJ}N5qT2cQYAfg#(>B?Ln7LVK6iVn^LB0Fqn3-?4K@|=$=s9nuO>xP_%eW2!4^3`>=0wN=K_(XSC15u;g^)dQMh{z86w+NSaGm*Y-Zs2PC>4H8kZlnGdyr~6!EUq6bI(JqMXQEX|X>BbMy+E!WZH?$r2<2rPjd4GClwA*U8V;+<`Q%8--v`8$aHvwqM7sg&nKO~*T|7_;0w5|w?LO0$iGJ5v=tgfu2Y^p3Aa?T-Q)zzA?TppQCvFLA8hrea3nz&tu}#u^V;~Y4h-?tPLPRux<9`H!xBxb&pvOeR_IR5|;+_+Xf+ex-m!X6NlQl1~7l~dC*a@Fw4#m#{xFVg2hC&>K6U(%q*Q0Rms1`&&<=4w)qPHkz(Wd)zuIsep3N940CKfYj_5bOtiPfX9chs6VedUZwB--i`h6xZc%Q{>-&qPGUzeTEagk;UD<>?d4$a~9T5c*FGi5U+DVUKFwU9`=i=0MCSfR{Qlk;AF+5pGH<=TpeEe@QVDk@Jh`$vv(tlk*$z7<52H^NI_o(GZata+6$Wo9-dyCdD^EAE;2g(F?~%RR;Ft;P_belU6-kb6W430*N8~^5^`b)FcW}L`;xIv+YkO%AeKgQP2WijT`qtt6f;~6DOr0kv$~)3blQh$ewtXnv@1eboL(HQW6LJnueN7b$y?hpjNn_Y(ECXnMT3OL`2p?GdvzGTzK3+nPz>Fl!)$CaL!re3180Sr+yRBNgWQG<)M*z9*?CZO;wMZEwm8+bmgC$EF(b+^bFqQ*b5}?492PJ3PW$#G5(Z@CfN6aKf9Eijl+OQN>27@v0<X(9F+ngaY<8hxYK;6!cVIuO`<yPY*t8`2<{%PkaX#7f#^wEO9m(DlHDlS-@)K-BDNogZ>pxt*(aA1LSnrGMUt54bv?Po7D&R<OW=9>X$7mty*$Q25>eMdxO-Tr(KNZYNZcwYX5c<$hO)3TcrOkSE12J+OThi+sdzHY7K1-)zg4L4B@#LNcCLayi?!izF*<?cZAo3QG(8|x;-^I*Q7O7$dYEx^@Dxr0%ll~#G1u;=i%r_RqS8!$3#_niu|>Ku68W{lReXCJ5Y-gUF^}ozk_kW?J@g{{w0NdzE=N{sB#C()DrmKdAGPyY=^cq(&5Uc;s_z_}27i_}+0DaE2TWvl=se9*I5q8tzRlxs(%J<XTU(1n&2AM6#&Co~N@X;gEh_cywC@#nlhbUIuk3OC!bGR@3m7GtXwi@i6%j)sT5;`~+E%`RBAv|Ttx|_zre~t=?!D=CAt17RH?K(20b<s=7m}a-_jS1n&v5TB6FvCuK|p1qhh-f^FeYX;rEWqZrsL8es(T_B1;y(2`mw%9EQbJuS|+l+UiWFB7JJX)LW6)XCen_F-XyyZ^>jGSS0?!V{p6olXn{k0Wg1t#8ixF5Y2o_$wAKxXtcZF#uIB=xA^-L1x|e&yH+;+7YnQ_w*K>Qi&Ud@|4YO2=`w^AuL?Sb6{ow09vMkv5M=1NwL=K4LX4Ksch`23YF6rn1qM>o^GL*;RYslSf@okh$WVT!l!4}Fy`snRB__Ij(4ZLrHi8Q%ZStPP3+GTJEGLaMiV=sKXo%p@h?D`#qJBH5R>{tC|q88l0ASp4CvAAr7y<<gkdS%E~B4Xll73{%GG?L&w__HjECd&Rybc@89sE7J=_kzr6@Q!xpcs1PXEPl9_4(F&j7SB>-ZS~*8GH^3^KLrz+gS8Ii$T5+<dx*u+h?oGyE%4t*O%ZY94um@<GI0in!JlQ;>}-RPoQP^mbni2Efb)gkMYp(J>2XiQ7p|FTfJY--zH0A?J1LS9fas3%=G{8ae^$$zm$kIw?wlfjukZS2B70i@CNAJ{;XJ2*!)Ke#Aaw^}^+Z%nNI%js3`E;2Er7OZ)I_!eN%c%*nP)G<p)}9w;2mUCCNgIABv}T4=uvj?mkK>XALvmwq{j!u%+}F`X9rqw7hg@b9>$-QfXJ^s-o__hd@vK$V_)c2EF^LuJ^uqkCK1(_8*Fa^qI%z`2Eq^%m7dNgySUOVc>CpHR>Fhc{FYtZQZ2it$x1oArW$8nF2f~YW`R*H{ElTFA7sOQ&g%Dcx5M4cqMr^5U{YctUVsc9lXjhLu1*(^A^GJs%p>litXdZWESSiueaQt|kl6${S`}7-Ipk(rH=wFA(fX+<auTuNt6tEZW?`6}j;4p66Jo_(gcX0hLS0KH(w&ri>e=p?$c)|`278TjuI2tg=^P>&>a&XpXiUucNqIRwQL#;vvRkm}xGFupvtVm+xjZE{WdqR-q<cu&67VRM{SR&eS<347jC*N{)`u3TTAF;LLP|cdyqp8Bo`XbB7PROy(K-4U%xklOkewm-587t+d(K!fM&e|)7HpMf1EByi-w?(`71r%wdo?pi+}RGq7&C)R?uNAWBM~|71kDCaBzozr4tf?5HAi0O<4YU`tywbLI1Z<_2~wv!V8&(Q43+*}QcT3tTfGT3M7wD#t{=u#*b>aBLS+!~&#IOt!*yx}OD>Dy;Ha!bRW}xh7CFy>6^6(>dfm5ltSp%gWIW<jBP1H&mktC!Gk{ROhVOnQqUm9uTzcPcfeA(1=|$qiZ~U{YsZ;jkBGHof{pfK&AexVS6V5ahq~cBuD)KXtEjj7szN{>n(S*WReg6v+d6P~x+}X@%LN)TR$4pjAzsF5D^;|;N{fLBhB+|>LJ79=pB6Fj;8%P*tPMK};I3uwuuqg@+iCF%7qj1)k3FaCtXDdr)f|)%JXj}6y^JOT<#WU7IBBI;){V3c$T!F*A=?U&07Vy?<O?P(!qOsJs;h~^n+vFM@AWSp_imP%Vkr~pcf=QN%bWn0*vDLO01+D)5Lkm8?W#N*rm3jSNibnM9H?IC~{PGYteDToL|D_nPX4mUccYhvLUTpXxz`Qc>^*K0EnP|N()=!W~@4P%f?FA-3=K;=0Ot1d4NSuQ=2&ZPK4d;u+kcc#Xa!r>jAaRAp?tD{$t0p`fY|Tm=0g+)nt3$D<6<0HOHrRrj=$Itt1l%AD-Pw4J*E2Fyd+z?Mv=b1`#%J9Zh%=kw7U(JmQ(^HPFLY^TULW`%Nd*Iu$bOR9p49wf%hd;tKCYk;8523wH@R{x5Ob5T3C3@m<@NsU;S!ry{QcX5AT1^`e!Ia>xyp<*vas8_+PNGQ=*z|KuDj_y7PVxek)sDx?ZUqagrPKVqZjRz10uUdCWY3#c`@EQtm#O^vNrIJNG5CEy)j5c>Un&LK92$-JI(2c2BLCFg?AUr+wcd)GSojIQ^tRN&=OoLq&z_PY25bbF&_N$+P)VU3BTeh_)hP+UMUhC42&pYB74fy-Xakv*!>nt+El^UZt$U`7yo_qfFt(`9B@R$>O89A0q1J_PS=y+eS{44W%&?6V!@zz`nkftv#kvjC*37~Bs2y^Wf-cAo~3G{NK{?h2>Zw?e;w>Vnky6AUE#8ECUP!jQ_=1^606u*irc>A<nHF19bJ->AD&~kMsW2PpIE%^OEuoYd16}j3!kNa3(Up-QiV88Ci0!T$9TgRkzD;;Dzbdzn;Bd!Tq;8w43WC!$p%;235Z_CmnIp}BTfZB*a?Q!RSRoUrh@-Irh@BtfSADhFW4DOIj73HAoRQXxnza)Yc(*DY1-y0CrI4A1%v&7@NP0GA5yTCPuyK3TNH+k#E!o3eJmZRd_x!K_^q~@VEvo$P3LLikWt1&4*7ko=Eg*0F0WARB_h_AQ@)fDiAX1dt@vgeiO%ajhtI&9x)j36vlrjG;%fUwM_mZUVUlnJq%E@zM8!14*7z-$dtibc%WgY~+9{MpiO7Di&Y>1S)FS>C7<XN5-`P19A7CPLr#wUh5>?}s-Z}Tx<%GM>x;KK7aVv?0#VIA9<Fn8CxwBvR;!;lj_>%W={2>e13szymOoxL&yCWj~)oDWwG$vXb<~B|~2ShLB#AFC2x^C{NNEH%Qi0&XNdnNH(EAUYA{Pm{a>fd@TQT$m6&dlFGOm=t<cJSXCgFm^yh;}OR#XH=fvof!U+&e>0ud9emvCO<B`9uR3OVeY2hR!elynBvDzNgn+{uwn}v;J{Fq+dVQDc%u?l||rNKagm`RbZo{dc-bYmg@z0#A>kS@DQF?Dy}8bZQv>u$5($yut%bP;SSVFX5zB{V0Ux(VUi{Qz9CnsnEK5xe!xU6#u?PG+%=W4e>oigS#Q^R$Bln}N99I#f#?Rd(}uW~m3cAZUJ-KMn8=n>#`{Z{*ieUEW1&*=Ykmvto{nBI90I$i<1%nTy0X60>%gkyu3((xuHq85O{0rv<zzSndIcjLiyt^aSH#^rJ?h3id>_5RgRi0Ub(;CLjnX#%P1Q&@y}m{h01=ru*H~bhiHzwrUWCa+uAjP3E)d<s*N+x@N2hx?IC@-R;n~Jp_#G=OoXbFB0~5;?B%uz7m7pv{*C$BKC|sXy;7n9Iowfjp99QQ%QTZYuu8_5#YRW{$ba0PeZz5Why1qyx67@10zud#21E13Q`tpFn4H22I8*gy^$IASg$|e`jMv|BljMZ?}kx4T3GlPj}2j|PE?z{UY^-+Gq&EO~c0TPiIdqwmc6R{vVNDw4qb$Or28Vj#9uOi#?ZQicdGEG0fo&Xb*mQVwp*INF_hWou;ZANM8zIDu9M@cfcUj~wi?3}~L;Lk4Jdx6LdyWWJ92_~}sE?ZEogos^4PMQw9re%Ecoi~$H-{3H>wH#D}Afh%f?j1;AC#XB?_AXqT$V7hd`Y^upeOIn@@}#^M&PPjyd}9^de~y+;p1yJMN+5F=5In>lzZuRQ^LUbwdxk{2u1S}@_ziQl4maB<f4W-BbVnc_M^1a%&rum<AeKF|5v&rYSJf($zrGjF)mo<U@nZ>@*ky5(hhacmW)HZqiC8EP%I!o%a=ga-g_vm4bQ<y?iJ08J1=(~fu0AuhI_Njk#mX!$_`PGY+)gL1x1nwXL3dXWs$;H1bCk<W(!TQTN;K28(fDUGxKi_w*u4snIL<_@I>&rv9}?TxQ5z&8cJ#(&bdaSg%U^Bmrpr-vN?a7~HkNg+TaLtqyx{IMufO<04p9F&R@tJt9SCElu}z0u?;VNk(ES~#s=`EO*vC0l3PU0SPk%rG!`~cdOL|E;8L&&6<KefT5<zIM6E`mZ<5Ryai@9?lPyGI~;!T~cpU;xV-+#)s(m&yTU?%FPt*Cz*5Lv-bTXE5kMqPHk>RbjjFCs3c4R<7`tjbyl8=*@6`z5+zxSG2jsbtyyKWMV_aZBDu%gi!$D*sTc8_WsnLjF$bE=s}MESvRXuR%dQNMyE*s!$M$iLAKX-MG6O5SbzMF5J~YM8|Mg!nHWBf=(IEUJmcdyb5{`tAa97Th|FX5azYc-}j(yFB2=dM<ryCm|l$TWmg}4Qu>6e)0jBx)a6M)#L{&7XY$Ywi1jsEKZt1Td4cp%B$8u2$U^ix6WQT!*!k`gb0=NCQw*WsZ&r|y{CfU;C!)8K>@E`Nw{mlV==t}!kEa|FwN7C9JSM#EC!-_^Nh?1Rl8!a*wc>vMo1K?FWiEQOqPWWIbmt4WXNZ^rHY<A>t1GT1d)#S673?XsR8d(;kQBVK>p40*kk}}q*h56ms480Pi2QVQzzP9Tn`wUWIlo<*5FGhssbwEk0}rSx2~XwF{8E%Fu82FS!F~!D6Pe==C3IN2BJS~70d72GVs&Z5m1$*m8mDxVkpCRLMw0I(!oF7Jkm{uP`7KOjuNz^de<sql&mi=Hh|KX%E?194=J;?63iA<h5qI&>m;PMA_3<a`RsQ=}@$`r7aAj(lKfYfFpQFAh+BSzFksYARC0UTTOK5{Jb#-<x(b7jmcFyB}VZW*8hi^{A7HIM-tvUaq0U~<h<v2$Uo}&?wAM21a!(_z^{Y4_rNj`_)F=KC!OHm?GCFCxuVjo!fn@ZpsC!%S-*Kns55uI=S0ZH^g=68y~**dTKKFrSwxK~+8-$8nz)vErNF-?w%^jn@QsQAS0u*qyh`GbI{qaEunFp-&f@-`{qiKE&RWp4#7Fn?9%Y>|kKVRTKNNROD*JKab@?R_TVk@@?IUYvQQ@{eq=>RqMszs2c85{XNoM}rIznZ4`lR9zd1j88pDlM#ulSk@1|qYl?{nP$BIK6YYkVg+j^vLkI?1*_h9JvOg`9m!-#3Qqp?HDXt+Jl?!Q&CV4opAAcBOjxl9LUKF>ZF3QXtSkF1u$`QpRY;r{lq4K@j-?>ujciQh-0z=Y2pJKx4xyGtM6|S1zO5d}{KiQzLAuK9be7bI0g+Y*Ltu4j-#UTVU@?EQ5*9omqD!Q-L*MZqVrh&`5>*0XvBqHw)Yvv@|E1H+e~u+94oes+=nAP*Ax;SQA|ey?D6>e^j8F*#EEg$PWCNYwYBQ-dF2hz^I6x5-nu*L4Od%d;Wyz`=6kAX{YsD2`kGtDY`+<ptyoW8YqNm+$*0_A4YV&8AtgC(tY_l$MwmA}4+O*M#ZfkKN_noM@qz*g!>_OrCPpLU&zk!BISGS$MA1p`R$|)Qz3xs0wguDcY<Em+ipS9rERxKp2SHu`tA|?t2V&|%=id2RK=g+DcFmimAs{b4dRDU=P#%R^lirh;uOIFQ*k$VYd$*OJGn^)xb1fq(3sTM5zRZG_IAI5LBfM{sQVc53$UG!len4js4FQ@fe;9|{^XsBFSwJRq-3uJhmx4_lnk9s3|Q=VBmTjtMnb@{o{wEu3dF28Pe_#La`hbpbBzR$+0LO?X2X+#EZaIg^+3r+f!&OIceS!|pxG(vC5dU=?2eGj86z)vn0F!Id{@IQ0B4iep@_Q=zWL^UP6p^b=6i>E)h09*n7__DP~>@<LiL`<aBjSqD35z%mW%4!aXboXTos#!77I>NlQ0?`E!l!0U-E$EHl1`j4;C%8BWd(>{1y`Ve4zp>NNr!?!C<j!yGW$pri_<DoJ!0$C(Of=hqzOlf~+*S1Hn|kLL0LZ<!NOY_>(Z;rFIw`qX!|%9ziQ{WO%84!waED99mr96;#-4n`W0Z*9<U{iViRKsc{l`dTMC)BBDal0Kg~=dpn~3OR!_suK66LqP>36Y!aOFV%fL{HfStC)eh1p$1WELe~qRa2B(yQhkC#%?-SGR1%U8oS>JccVo<-c(^6>cu-9;X-y(Ef?IeA5cf0&{5ZAJC)xwwXh_;0L(48yM&knP7`B;jhUKO~1(&hnry~8j0qKV2u$bve=IC+C(C1$m3{ejIegs8ASPAw57X?0cOP}`GEbagc+(d^NQgZ^Sc4~Ye>uquoti6^i}sM9j)N7aaHzbM|}A_5_zkmhj0@!C+X2cxQVGmM++zz3$Mz42DfVq3T?lIec&Xz*YG(`qI(V7ri%IWVKY3ktYU4CH)UvnU53Uf5q=BIbD2$t8=NZ4R3H<SQX;a6Jme+=-_hlY)uTV$RjQ}Z&S2MZxtiysdn3{Ps6Fob8OyHfJWp*956q`IDGjITW<WIPB0PJ{r#U&PquxmpqjbPY9koj$db3-H!k3ZAs^7RJ!wC{e=t*Uu7!MPv9n#AOZ@TnD?Z7AXKmxG(sg$U(Kr}{hhsZbktNAx))ibEk$V7Uo*NQKE^<&jMpVM|fSV-pijJE&AFTQY1WS)8kXOzXK#>E#Du8HWf<a>ybXnD6x)Tw^A!#nR{vqgEIeml*(m?8l<oCsEivsMY_y9*YjLb@=q=U2ZyM=cOfoDn9)20SEILx`$oA(2?CPb%^|9{e4D{`=+)HB=(|N`}bSGMP%h`Jha?PJ8zJ@B0pOrRS+Q^!J~VXr8;rD0BAhr%Yg?s{(za1ChDx?i;;Vof~n)LBH^8dLTBq<S!C)($HOGNX)oCd0hX#ow|wSv8?sVs!K6#r=kuB2+ly%-~@L64J?r~{Z0W={&T$QTu>N@$g;C&;JewqN_UT#VMN3V=}uli6mw>v)C(pA%rD${>tI-_yKsXDWLXfg`>04|pT8-QwJ+T&L`3Avf1sdBM4U9kEX{bI%yYiSeP2_YUvcr)iEn))v%BJgT)VJg6VZNqj^AGcq80VA_Tq}W;)2uw2+f^eS8>nbukal+NCu8bcPT}*wU1lmnk5+0&B2)zPC0^d(&Rr-SR<ldg%tYhh^YROLM54q`a&ucDFMWe=W~?giO4H8UNO&uh(>sAO-H){aYf|(y6jA}Hq&R^EX@Ylua+Qv%F1h!3+DSz{dA{e<v%_pTUhBWuDAc=Q<8=?s*d|F`l+w=!?oXf!cOuZ<L-ZcmaQ5hVx|tjvcLM{hsGh$DESkQiH17-foLHnD*9DHA7|n=hVC^;%?zbGn<esWR;vNjUaZo}tzHN4my5ma21NG!Okr|!jzmlylXrBIGqEhl>3b_6mJk3kEfd+Z2PccaW(pRC9wO0zFDxC!L{7c@E)<hy^2-Hpg+y=ZDlCwMyy?*+>}y0;MTk1CPy!he8Qjm0g*RQ*pp08c*<~Vw`?0<-RaRvaxJiP8mx(0+lVu5sZUT4ILB3IV^@qh5&}r+3`4W*?PhJcE;twV=tQUVF`jCkX>*y-@vzRpchhPF=BIc|6^mK0{AS$omh2BhLj&}ZnYmvx`jL&5&zHEG(Tge|>a+fT6AN+1nCsssQ+~#xUfAMkYh0hmfb^5+Bt}I|wE|VzhPUTfs7BJq;LkcJpStTdInwuB*s~$~;djXO2I(0ZnmjfbUNG}g`k0=sZCA)bz<B6ypU|5P<X(||i(3xOMp9?Kqniul>42abcTKtZNP-RHbLn6Ttn|~L7&4LzjSD=!GE==OepLIk`vW1EYL}b!Wk2tIch$>K<{HA_VH$%<UeE~6mi3a7DqxNP%>`sow@5pIdTL)(YD}kbsrT)+*Mo2_(PW_4Bl5~BG-xF5iuYJ8p?0^A30Be;RNIZi0RU#@U`FF$dpQR68GvNPRb;a=FllAzbN-=eQ!&Sxx7YYB_W%0wGt=e{yoP0pkPSa?`MK4H}i3nTe{B-DPbE~ctUEIRZUM42_gUrc9%m@7zq!ci5F6iffl%xYt6^51<rptepPRnzE84|6vRD#f6CVB<H-Sh-I+Oi~uSP`Cy7I<aztluyT%lRyXt5N-|6o4DFZEc=^=oi9ZBBME2pKag-)jaOW;EhTW_(bh>lL2PVFp*Zj{{g!o6WLw5T?kBPqN#>x#Uf&H*J-G&&P3W)&QoClBzh7b)6tGZ_NolY50hc$>s{Y!&GlLkzD~r_KQ7}Y_J`#-^hT7>hGd?UiSK3!4#gJ;h-9MaepNDB0MRK~=uh{(>;@(YSBbwG5IOYHhqGcbAeu0IfakR<_D1Dde8q){Eb?8hQQ@~uLv&~q8{0^9_c{Kz@EmvZ8tJe=biUTNs0xbL0$1sM2h$~(e0gmLktN^q3`E!L69(Ng5f|0l7T5Uoi5?K=JD~8by4r2z_3+h4Cf~KqioG;T5NOCmeZeQQ^>c8EGn7W84x`*Hg!>ZI)v<Rl?!ta!SqbC*>E!ApAR0W(B}0%%DnT<J%q^-M#@}f@(LViI{c=T76)|q=^S}T6l#Y1oX;Mjt-8Zk_7Hw|_L?-@qAAG<}<gtH?q--Iv+!fU8{K{^#P0v`!L{97cJ&L{a%5KM4m4Jyx5C55!QUTGDfg^e!AQp78Lleb+Q;Tn1>>ckw2DQ=ERU;_}m#dk>=vemi#h6%KgjpHe=1S7{;#=$kD>hp_qSR}j%!|!{v5|=!@}n!d1lMnyC0QO6f&+U=59}z%200*B2lg@?1xuwo#aKHg?phK2vzTskrQpwEJbSsKNEjrd_-wbS5H1oCTN`|}jZf_0rwBkekX<n}A^tmBN!j$l>|`H_%YcMBicBoakbJpFRL&hhRR|(hR5d$2_6(J)u1MK*I1I!uSD|eE9F=n-n&C5CAZB>IC85M`fmJB`SPwTNs|kPiNJ0q`RZ_46^wb`AQxM~}x@1vYG|Ph_&{KO>#v=Yq)UtUHE+{>Lrw8|wf#+yvVs*K|QO?9t<l|fH01L*Y6nWf;EShWYA)HcLeu0AX{Wzf2C5zMIG7q?^SXr44rx^P0qbGfwd=BK#CA;o={X85TD>!pdSR~HL<Qp&96ZFH&zVzCbuqv(PWFY4zoRKt5ndtCqDlzu*(-e?pOC~9fqH1+o$Wg?cF9W*NB>t?t;q$+!enPd6yk;$1&C<qua2zhHt7($o3H~e#AOkAxvIUM+hw&$DK+Bfj)~iOZPf*>Ep;-$SAFoxCa}b%yL`<&(zE}W=hHBj2k*6BT(!9R{A~SveKB}Kg%4Y#oW$Om6AX%kSqH=zn6r-1l48Rv%zpPnd{SE}C5ph{zMBtZA?dj1xMzZ4BRFTNuUuH29iF9!CIC=@6BPYN{dR77Pds!o9<lO?|YO97V(5@eL;ww;8mY1dLC#6sF>?4sGMm6+cn_FI%exIhBw9z7wO(wq+4)L;>|ESXzh<Gk~d{YGy>4T@iB9T*YSP1M4%jR-PvE<?lfd0s@{BX`36swm_zWF$(mjI%3qVhCLWnfOh^PRF7Y{1Lr#v68mZE0EKyvHBs5Lv)Pw^<CTWFm&GQY{=&y&pX4ZpQn#Ui5zOSt>BW5-|mF`iQe&MaAy33We$-(JW?;dqiUSgb={WL~K_lMY=Bmi3mc&Z1jj5%8JZ_S-BIpyz;vgbn60XqRxe9G<CH&r|rOK;A(NwvEk?cFmXYzO<xsuH8Q7r4U`e*H8Ojd=<_%r%U@+dG7)+Fk?!h*G!BA#+I+Ba&wp7<R8784z!XnJQ%q_o5++>uXLp+_KKtEZMY6VECgmcOiDGEg<WTT%)ia~*m-wPON%sOMhfKYVl8mc_IVoe}48=g3_WuUg!!VKUr+-5>K|jxrp^7;vl=ECM%=n0Htw5|^LO#CnO@Q-am;=6v28q?EMM>Wk!<;3LCzZ?b;97$-zIF%D$3^4ayN){5|INoWI_M6<^qI)I?`=V$A130>{47Cc4iWX@^spuy5m%2aoCBJAJsu<}E#D`$!`9NI2qTfh`hEm)kxWb^Lr-MF%&#1{?w^1}L}xe^kM`zxSpBaqv+Z@eMJX}=i;v4r)c!l}AF6-GeQELIW($5jB_Eal((bM?4%PMVA0epAnL;;w4T6Z-RG^v`6FEZ%DHN?-wbDtyH7olv!Ms}OQ<D0MPd&Mj=iB#J4RiYT7wT{jQLDh<1Y*HfUH#D6afMWQB(hj<9#MQIVzIK}USdVHrD&|*0@Wk=F79tC9Pp=P)n2w{#p{4*UK`eeW}>;Ib$aao!HMUJlG2e4f*TR>mNiFY5Bt`!M<0~+S{=sMo8LVsVcVeeIbFW})%=}HF!T+}^9nZ3#5}Mn7^Q>-Nzqz^-7I1IT&YctV<dVv;sqpuF%f5Tr97=e=Ok?R+R2RjPXVzCD=48R5;nI6CnN(M6uu~L;lKWxzJBU;mhuI-M8Yz|23rtF$V3ycKPMpM5K&`Odh!etCSeuXPg7{KB_ea9c^Gw`1ERIspUDG_M0BH*2eQ&25uq)82pM%mRCLerltrQoHM{Vp8v6cly7(Pgj)UwX5z|$<gStKu>4W}Y@jDuH)Pr=4)kMOgtOqCmtJ(ZhB@Xi5!fBJR>xCY2bX5=#GlHB1a$!O(IwTk3nUb)|^2ZA+z{*YSW8MuDbJC#ZLgbgLkJ=50<OH3L(A$|v{B$)vXyPK7-^>W7bmFI0dFZCezg%yBwTHNRlO%5Xfqkp4-eg?dA(?mHhpyhF=AO=XXIF1>QZB-cBt$fzr&gq>BP4eI<6cihPk{=`YeeMOKHMdrH4?G0mG&X8iijTduNk<*l8L(aDwL>&#L9_L9Q4<Y0s54T_1iOqXEKqoe%Olks`~w}cXRrzEauk%%?r61@7pI@h3_=FzvcxZ%T1~!gG9Et{?V-OpSDC~i)#)iWk2x4m5!V}{|m>{68B0wVV~)FL6`K^3IQ><Fm63WWCUI_sQ(f%Etl^71Y&(~O9G7lrsjvprXit)iKz!r0+ETc&IfbNB+B)3imUWnV8SES?n?$lFC;&P%yA}i0JNS$O9Ot&>OWCWiDb5M``u^Nw$Byaj(4N_hnqUze@S(`;THNRUCl|#NdPB~t2sG4-$8pT)o9fG&QILZ=Jg|oB`B-KM1+T8ChR;FC8yiNXva&ySalT}<Khch@sY^cReTBCrUK)vnGD;eXMWUqq#FZ}ICG4D&l?jL+p>*QSkHV4tT@{Wh-@N*dprq=h>_wnMdfmk$e?~!!{udX{!<bz+$Cc7{j@2!!S5YCSI1qBGeV*%Em$gzh{nETN$8sNDfj&Asbncj^)C8vTwO<6A64J2?n*mSCAp*T_f<<`FV*5UPDM+3TCYwszAN7qUgV3c8^LP$>Jd5zZl3(b^W_Is3Vx;I==+~jiTIT+E8xZVAD=ZLF>Y?_a<vA;`{~Jj<-6}$$SMul|KbhhaC*5Uryw`U{rdRx?z=CE{xPh?&By<4jHFoJk0#~IZ-35Z;kV<ack?_GOFx~Aa6`5%u+$wICR_<i$bjNMyGoE?b0p&KFYAXy!=5O5Jm?lOg;omxwTaqIfa@dj!|<oR?*dc(9^-!gyHA-$7vG=LhVZo=nm)DUeah=j)8Zx%TTn=Yh~3VbfqT-J$Yz(mM7fuU-N*qoMwm#yJz@?36AjXMB#6W+)<K<2CU$~N>-z!u?GkkG*Yud83q+f(uUCQJWvdoK|0gcM3`|%VlaF<%l)=O@W~V6-BNFE1|G1C#kC5n=*T_wWz3)W5gvH?v`Y5y$5mn=|g}NRQ>AqGM&ErI@`_K?c<hR#JK%7yZ>cnt6CCll%$(~qMm(O4X7cnrA&6w|5`8ro>b=g#PGB#U1kZ%+_`mD+mnB+o4jXYO)NdglK?wp)rpX!-Sn&?#lGAbF$F8us2IM7X1r`y*2R9q&i+p*CFi44VSDAd>`3N&_9iFJ3<Z$Vf4uWvUflwL8kY}wtDu%8cPQFl+metx>W2gF?KcaM|&4h2<z`OM#H8sSgDGp%Cq$1omUe0R(wboZUy-v|40!g6qHc%L>Cy=mZ{bV4MuiyRc<_s9QurUv?RsDp36{OYqVX#;hS#BaM+=@6|;%ZcB5w`98!XeEi?n#Yh1T--!NNbZHlmK7hR!>OjrEH1syZc<+k2-Owl4n4dWcl`){A~MtWVC!);NpJYZBY3ijvq3<xt4T`1U-%y83y;^2=sO#`(Pr!GcG_Xo>Y_7%Ji(UXO-efaxW;w1sf5L3pOj1LjrF51$Id+Al=oNtBQrQI)hH_a%a7YV1fxGuf9D%FK7C5`f`?Lk^)X9j;(gyxv}}%BihDltqil(&<EKrlIp~`C2VK3@>HTQBSfXatRb7qu)6=|HJCKR1tp&aTSC2Ki+M(Gh_0*6{*A9o|=Le!n+C_oxxAfboGly;k12u$*Jgxo_SHkazq+4#{5k^E-<;@etKXvY-1Ap*c&D6MXADyj7yI#H|Lv^<uQt8;>4dyA-apeh8))~6IS_p6;qB+^;^h_kuS^1~w=pi7Y&F!Zbe@zn(H&BcrBF>Te4b@Kuy`P|1f=ZupC2Y9tKV){_M50FAeus`HB$k6Y8Tekwd2QE06C+JrJ=bwRh!-FtJ9Ivcc6=gY$4_p=`{{5BXa*L|T`+qQktxtDgpIImrI^9IBqHi!zoxJqf7q>hRO1o@M~H~&uzigI2t;I!HU{HfX7-s6pc?Lz6pfBV?NFB(SxQ82_WK*vMgh@N=mEDmB3hsO2=xvkBG<OdVUMfVmEw>gsL552jV}t*J+EFR6Bi;^!xf`3w6qGln_qOGrLi>Fz6rmni{|EOy5$R6L}cZ+ZlYIgyCs&tUe3<3_tfeYPJIi#Z8X^4?>*l9qrFW`;-NCJnkAo&%D$jO#AZV{A1(Cu`Y_x9%x#+g2p5vwVp49#RqQmoa5(#i;!co=jNUF&^N@&OxOWv_hAj}I|M^bzg45Jw^pg@*0)gI9qyO6<+FXOLnNMuvHZJ?-Ga}MK>1I^-?ld7XzsYQX4Y%mr*OTaBBOoG%BsVaciik_JxH}JsM)I`64l*NI`zH9a1aswH;@#bVXf9_vT*PJ}tA9+gez?%e59bxjPy~%fOr4w+N916s_?fON37c}I8Wh`LqS0M1!OC)qVCkI#G?B>qDcq9>7>UNHKSz1k&Js4|PI`1;B9SSV{S)nb1)tVja_FpdN;;AA?5w%uP?BE!uwo|iK4*0>2QrZj_2v+6EMp>vXtoJqNkp`!d-4KuLzrm4{fX{s0TF|7ISCeeCR!jfOD0hy?mmytkASSX$oh0Z#Ps^N2pJYk#NE1eMTwk1bb~pr!d(_j)F1T(LA`5Bu0s4V`>_1JwtBtUeek+4QM+lKlFE=sU$0|&HxYM33SB?sx4<$}YSmfSOP^z+g`-~ResurWEHj02cd!NK5i0GD2gd=C-9L2)raU6L7Mh%N1Z~r`kbZ~zC7H;6P)P@WmSOX=Rrt?Zd;m=#Ok{iQU&h@o65R~^ivao0stA*&0mMR>j=B&Y$V7(n@c}Z4naIggeF~?UmT!-{RA>&#Jg3kPP-Y^(*20pFOf-ym82nlG+q)0)gCnu3dyrkj#O@=8^g<>gwG{qAiZc<_lshfBg@B3doi7j3Uhp#Wn!|oMF(#^y{DZ*1wRv)F_XPw7CT2(`=y#{f)yaly#&++|53v0(acO@CCjn7ec{dya6Bvek8!{3Rl#iN=M2@!-Ip_o8EJ?n-f`~?1T|UF@rc6|X&eDxxKCxV$!F#ylTP{zn8t%82%Tr6!o##MQS{S_3#_G4tTxtW%JYXWb!wAb?F%ii+-=6w5Ehf@CC&h5~dUiJavx(IUkJrUcb-6;K@i1Fp{$XM<LEyV2qEq)JPaWWQr@Iay4S6g~R6pfRVZS@w714#+CLTDJesr0Q%3eSS6HS5J5B|L36{AHW{lAYLX&J}0Wb_d}K|22w!&{l?29W~oj)~ZtPfMV@5Yb@L&oa0I*IZ_D{J^E={2ntW-vj!anaJBe;pH1dw8#1ta=^iJ)YMfygN%J98vb#<NX&B!E+r<?JB`+KYa<|1i0>0SO&w))+rSl$%rD(LyW3>zL}Js7>Vg8XTd^)kDfc_gti81~WCby?2^gOC>S~J{X}D>SiOc2)R-n5rE;%cm21Hb<_TO;gn7y}oJ~_vEYxdq=3$Dv!VlMJ<;;7x0>q7<4QAc>;UvN;n)a=t8+9Qz2#5u(~y@_b=w5dX#{~W9BNE;do5q2vb{o2BJ<oswfg5I%oZjM}rzIM0LU0&cR;c^)!C&lT;rYGaOTn18D;0#TCXIo^V@m8B;4{e6fwieopkhtmye#jLORRH=o6kq^EJGI`Olsuy;6Pa@7`=D$wkyZb|iN`*%yo6#pYW;zmnAYaW0;xmD+F_FL64m_XnaQc%g{+%37soy+ea?>G;nz$E6ypDy7snnvN9{ATDfxk-Oe~`aJV{I}5+U~QOIvf{<`hEeo8p<6fQqx5h)DYVhsmR_Rk<j1+LwY^r*aeh8q8D|pHA};wqF;YPI4gV04_dVuHU2%`qG87<^sv-C;WgfCNiZ{Sf7K44dfxJ$1Yqv%H5F}1&IoO&y#!2!~CK(c5Uj%Rh;z#?U+dSoD{>>XiUv?W0PW)Z%?Cg|C=ATn3_YVPt8QvXdB|;nAlw|P>O_!^l+nrvR7hW7NkXe=f8xN1!?a@ts{5|EAi1ne;yNg@#I_B0`pF`QxLSoMB3Kh3Wq@t-&wU3t^m93=O9a^Rs2?4S&;1`i2G$Cy8FgvI4G7ZoH`^4*nf_lex$o!1Vn6K8=Fz4Kqa+vUj=mV2i0gXinjMjjy~Qcd-?YMHy_t?J)4Hxq?pKzIDMFG!!G8|v_6YTNL*yCUtOMvO7Q(1)JTY^RpK@Hvnf%KzR$!IqF|e_1C7(5U;ynvTl}*->p}5NSlJR1(fsTZCaS-r;eK8s^CWOQE?jNkQVK#Tm}u3+7x4HpahDOdYXOnh{AdM#)<}QY2d%C!88ASDC1Q0D(1?(*(!o?p4Sve5$4mu(R>|x%IJ>N9FgPRl&#u(RQTPRsfA2nmKa0m>2pf=903LVmD6P>W7J@MDwxc_A(L0YUe`?A5l-D&0U7||hmrdU91RJFVB+vz!{-v5sq#Jsig@Z&kqoYiG0u#dm62{%ixOe^K+O=qe$>S?W?=&caww9)tF#A$`bVP2nuf9!z_;zR<6ux#^^QWxf@c7dURwClM2r~Sbs8!&Yto}%}RMI7R3Xq7fH+q38Gfc#ylr1lQM<&ZnW|3%WOD^c}-!3rqCEBS(xkEXk$lF<&&;Q>RJCkivQfH$vyUmjHb5WS4{!F&s$D?Yz2jb;#7xVImyd#YUo#k8a@kL?bvn~T-Rz0E%OXo85GT6y|fx~4$@NFlady2{OSNEVWk!g3Cg#vU;WZID(un-WD{Ck%RzvglTDHK|=1uB<c%`N(@EQKCli0c#c#nWY7{(K^0Wh!ttBI2Z3u&L8TGpU6(lK*a#?o#9aQMC8`AD@yw%bbya>}$c0KBe~p{)sYY-!HP|#Qb&X*#3HvQH=~aI0{eHUEe%3VWl+glTd7jiFEf{CobgzBCoT19=-YpoD2M<{IhSDzYF|~@)=0dBchAEeg=*;CTcVOjQakr?7}-~O&<J*5aVJkrTF)^jkB!P?FJqrM5J-~44P3~xFqFVEfBl80V3U)Xl~&f>ellR!;4DXE`QrjyB;oEj+?&xF%K@xy@2D8iRm?AJJr`Y9S*^@%tULXY=`}6zRqkJ{G)5jmH<bYD_4i#zJcbw$){i%nBGv`SomdqgU9+J(P=PPB(ko`d(-+uKxAJkH)s99H0vvLF4Qr8>rmvAn^)hxjYT_NeMI#WG-naCD6H||j>3EqYT25<RFfTuo`$^)8WCIsC2eX8#MHj1h2!;0${<rd_GLRRJWQ`yK6pHd4vXWDbNk@@g6&!|lym0Wqzn5ZD*?C!UGNsUMEtNWCQe4X%LT+$+e!Hc+dSZ_-bF#%1$@yZ9MB0XmRL4PzLA>kw@vp>l5L7@2+L(C!*usZU-N5<GZX=N^NJ36AnvXixRi6v#R-wQbmU#X!9*Ul`%DL)|7&)UbpIxL?UR)i;5?-V6c`r`M7z^y6N%k#azyUimhU`u;W%uVzYK`9FpD=l5Yc|WAAy6PiB)XG4aN(%8RFqR54ZW`oF|`H4i~w}{zBWV1})Wh$2)lmnhg08P8jo)(N^pqT<$Wy_^duT+nEg7QGOWJPZnmqyN{2;v6@LLhx6&xI%BR==oxML?pD6ISsD+k<Z{^F54cr@j=CEG(VVRI<d(}+A=FHTHeFZ%*3S8@e#2o@-9QJeySs1Fz^gimxP52-l74Tw0xJ8IY?3Y03;CU3F#(cK{E~+scV$$(FC!Pjd+Bp>(|`iY4D~e1P)V!@ua4)MyR<CI=P6C@)QdT1m~eMrd*zXdsGzj<3Mp?)WWJ<}(f0mq-HX#&o8KySyh{OO{-ex^`>}^BXMR0cr%mxW)jMZLSrAv~v+h^&zB_!?rPmZQwEn)<L+MjX-lx3wS$fT^SV8B?s!3VV;YU;+Mz{XzAt(crEmMW(v)2I1D!xyl(Ts@RKtPd~^tOH=5pxM?uRKK;NB_|wCRIcS=kycTClqkZ$MP31ud+pSa83%f|B6;Wu{ffr*hT}cdm*mUQ*($~9uc*wJfjzB)kFmv*2~sx^CiB&__k##Cy*3dKY_d(g1WPQ*1}%2W4)f9?BTGu>caPvVJ09NP;?Sk{su%ux2^Pa{X2z(J|!b}lp*US5^-D~WhU3B0nxi7&LK8!ZPlzNVndwn=O8?d`4V!!W2}5)|9JZ8ALy$tucP}65v@#AA}m1^EEBt*9%XzYA`$La(4t60Zw<+e2kQY5M{;pAIev(9uvJ=GMtu2-jz6whp!*=jX73+O_jB~A`icByaq5`agnFnvq*i$SVD=H|zFEo31ZF7ba&bf#f!wD8s6jWGI0=)^<$9d0)6;Ogmi0Opg?>}?_?VpKW+m8AExBWImZO=EM1<h|25l66RUn2cJbY5{A`%fOvss!KNc6&l_h2NKHL{<4Mdh<#yq2}p0Tp;H)q*L!thEisAD>hf0Eh-=blUO#c|fF_u1~0&WYzbYWTVfgzuf1nfF>=jlX}?eTAoay-|HrY3V|PV*}+iekco(s=QVU^5s@x$m*FByCSp2!ISa?ou959$7h9l7lZQ}9N3u)wl%stu*!{i9zoK3MIu5~#MMSp7`)t&B4T!icDhH&KT~z4M0<Ln7{3bNZZfv-ui1SM-z&Sg)9)G+pju+(#*i&$(t(a4x^GvZMNNfi}ahQlEX1vfIh(s*2=^n{Wc>b>FrB7rV-9Mro#D_Mcu1~0iIHOi<MhW!0#~IHu!FIf2_jgMzbs#EC-BjaKY`)E?bP<ZbFp))kdkQ5@n8+eN%1~0t_Wty(Ok%lzw)!78^HXsY?H`d_Ie1kSiRRpIxs@dEZqj7&3nnns`H-3VX_-tcJq#^8L}c`jcWGNdVPeHf=v9vv$=Y0A8uxr%Zq=?%qezx!izI9B4eaVP6>aJ#0hCoz9+DWg%X0*|7OX#^a$eo50E%>%DFjQ*u3noRC&|?ZF$)AmfXHze1`?UBxmOz1;Skc+n9H$Q+@UQCh+MWc-Mo&gPYXY*HU7`)RF4jcg*C)g&o=XOe)~|a9`}ZG!#NX~E`N)Vpw2{d7aP;8=OkdF=J7r$!T25N!(tkWmN8lL2>zPrZ~Fzx`9)&)l*N0e0TBs|!t*@W91*>eeVB!Vjfu?t26=e`;zH>ceoZD+4zGk|qQ&Fu;2dP4hjJa_3Ymx&aJ?CoLt=$};dT@vavPZvXn~c_z<WiRSk(o{yknvz{Ob_>`)i(p@KB1oueAN{{#DzV+gyH80)d$wz%jx^1FR~+pO?Lw$-Z*VP^9|D4Y=8uiI(vz1b>!uqtoCTq#=~^w>KOQP6DD8tGA-NN4PMCp<YPQBa3{Yk8nvWX%B;_>D{KqMB+mZ-zcXAiEN|3e~ABVN$*exi;2nbBvK&JXpmRhc#yc-4VS^oO18xGU=ywYVdAO}Rs6QO*tB@qniZbH!T<mMf8rsw^#'

def official_collection(code,level):
    """Read only the same public vector endpoint used by the official map page."""
    import requests,struct,zlib,base64
    if not code.isdigit() or len(code)!=6 or level not in (0,1,2):raise ValueError('Invalid official region')
    root=Path(os.getenv('MELON_HOME_CACHE_DIR','/tmp/melon-home-cache'))/'official-tdt-20261202'
    root.mkdir(parents=True,exist_ok=True);path=root/(code+'-'+str(level)+'.json')
    try:return json.loads(path.read_text(encoding='utf-8'))
    except (OSError,ValueError):pass
    response=requests.get('https://cloudcenter.tianditu.gov.cn/api/portal/region/map',params={'gb':'156'+code,'level':level},timeout=(3,8))
    response.raise_for_status()
    if len(response.content)>16*1024*1024:raise ValueError('Official boundary too large')
    raw=zlib.decompress(response.content,47)
    if len(raw)%4 or len(raw)>64*1024*1024:raise ValueError('Invalid official vector response')
    data=json.loads(bytes((v[0]>>2)&255 for v in struct.iter_unpack('>i',raw)).decode('utf-8'))
    names=json.loads(zlib.decompress(base64.b85decode(OFFICIAL_NAMES29)))
    if data.get('type')!='FeatureCollection' or not data.get('features'):raise ValueError('Official region unavailable')
    for f in data['features']:
        p=f.get('properties',{});gb=p.get('gb','')
        if not gb.startswith('156') or len(gb)!=9:raise ValueError('Official region identifier mismatch')
        p.update(name=names.get(gb,p.get('name','')),adcode=gb[3:],source='国家地理信息公共服务平台（天地图）')
        if 'lng' in p and 'lat' in p:p['center']=[p['lng'],p['lat']]
    data['source']='国家地理信息公共服务平台（天地图）'
    tmp=path.with_suffix('.'+os.urandom(5).hex()+'.tmp');tmp.write_text(json.dumps(data,ensure_ascii=False),encoding='utf-8');os.replace(tmp,path)
    return data
