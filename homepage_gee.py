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


CANONICAL_CATALOG27='c-pPK*-mTQwk7y0SNAy{mS<s`{FTss2t|aHDP=}V`I-s|0|pGHuCb}>wH9D%u)+KcuKpr>pEm34(Rv%6Ua8R8+Pe3gHqD%)>_zLX|L6br-~a3X{onrkzyELl_V1a@zyGIy`}hCxU;eM;|7(@EzUseQuM_%T{@4Hg|M)-u+yC?5|A+h!|M{N}{BR$6o#-|<Tjl!jN8E?LUaPHxMSbXh{-=KfVDL|1_w3UPjQ<I2SND3`4;+|v|8%XjRO7(hKY^WthxX2G>+X(Y^Uhy?dTGCmbKuxNfxWHE*6CyW{(xfL$!O1h`u=*x8KmC$ZtG>A149RRRR4M_abV>9>FsjsjgMx=8TQucMXUJ8fzGhE$H&_T>m29|yZqg5?S%uKF>l>Yf7Mqw&>8bq<GEFzPJsU*|8c;9`!QGT$Ft$9KluCAAK>b5t@6<gaP_zEA9SZsU<g3nDHP~TY-?ew^*+vlG5n$&1{~;2Y^Q$QK02eo%n#V}U#}k=n1Mat+gs&8cX(v77Wg~5>t4R3+pKY*yY8>g+pk3qbl3gOUTd$xf$q9*T<YPl>G|vK(!VJr!_I)t((mo<$d7WMv-G=b2j3@yS^A-!?oPEZWF3d@DwgxHbt5}#YWRi;aZ&d+K3g~B5DIav%Ce%1Iy7rlMt5P61Dyf>s&DjmN}U7Gk2+)AJ=yU7s5{161$sq=xB+@^pX~?!;c)ODHhsSsWbF5}7C#Blo!;w{*3B*lIz!n#D!0~`Indqqg{Ri-CkHxX-ut!Pn^@sM_YQrzYd?H&pgZ7C`<>kx3JjeAZ*Lv8_X`}DfjdWUS_*V;h~i|sw#0#<`;Jc(mE&7T21yoidv3g4z5S|Re7)}KDZR8p*FY}d+pzhwvv}JoZ?;~}T9s@1Xx=?&o0VQ=TDPwSy31#0UXKw9j9@2zy)7p|JZ;=VKo^;ec*@BUfHC-TOV4`+h6pTsfbMm;blRGJ=0Nwnm+4?vwgPi#Ui#iK55V^GIR`q+y<K^0olkbwUnw?l$G>r|f1Rwnz}@FEOJDVC4s^b!`&rOKm;#;G>@1c#>op2=7yZDpNESeM?p%!VPGhP4wCG>)L5{DT_Fbuc|IxWQ>MT$5=R*73-)yxY7x~^?FZI{k)HioGTu%;7*`H(|1@4BEQP(??0?mXEcBa{I&M$T@&h^l|ucYlc*r@&QWZwpVpg$(9;seJ<V2`zDAE~XQSl57>+ZDTr0^Q3{Y{p)5r`<SeZ!L9aezxx$Y%zvG0FF+tvB-g7I3LTeQy`q_{}|~0^60NM{~`%td4CVix6x=O)_Jks#BFc#HEmWSu)!v{W2?Z>J*6ttTUMYuKBo)R5mcZvpRI?Q{Nu5~BKI)uPMm$c9dV#*JJeoVZ~U(Z@I8<1_XjqO5uBv6%en(8(0IVh3moV!<Y&*%xlxA`YOqAEWz(Cu<0yAWydHThstC-Qw@<y@D9{ZcoKN?5o;lE6mDfug<r?ml`_{@O1-hH6zsN`1PLX@+5BA6OxLl0X4U;F_Q(BzB@59$@z1aQfW8EAnTQA0l)>LougS|!!TkrG83v}=DMnk8W0<-A+OXz_C-BVF^i8>%;USfAUwWf<-uiG5xZl{AK-N_W_j_K}nt9HSGd32V=ETup<{PS`to)-mzyC7!4{R0PPaJ$@WaUkrg2j5q_`>J(W;3#(xUyI%sjA8yfMqA8mvHm(vvt?p;m*`@;`Nd3>I1fRr9sM(OJGqhB&pmZgQ?^sq-A<if`<;t%_P$y7*Sm}N?Ylz`%(*7jk;nVa!lm<C?9Q)npt}N_%k3JyowDGjKkqA$%v;voPQC4_=fKXomyQl-(esNrG>$1MkIwwI=kL0oeDmfxL9(#v<df_CPrIA0U9ISGNP+IAyD8~8Pl4`eZ?ADw1b3A0lif|%Jv`#5EQH{FGZ(rOvas8m@r<B5CzUCRa(8-vbN!9;lXcC~{tt9^J|uae<9o1ZpMZPx`O_0M$mRoFq&{E>Q`@S1a9{-Mv~#@Ds&DaQ#~tYRLk*xTour*SIq-~*&S-F6f#GOz%p3$6Zcfxaq(I1F&3EVSJVBlu#u;W>#Y+x!x9sCg=k%QdUF$#xtW2-J99ReS7hN?J2#)oK=Mcz&v0dBM1QrFlr~UdaN4c>{-Pi{ln1}3@#~aAOaVBZ5y)zEP&Ec_1a_(`~eLD4=q&ato|5?Xr7kMrh_||{x_CV7B-iS&LA}arU^l0CG)a*KUL`$Eo=1ba^%R|&~sZ4WC3Jek0IOjn3pm?jbOY`03v)1*p$0yCZVTQqrlljQQHYq-;F-w6ahQqIfytR$xe4s#+;}-KcB@~he3*hEM7Fzm4t`%N+Y*p)nhgNqao;v*L92v{Mxs>vG4BTr<g&y*55cU3IaK#K;Zewu5d-F<T5O4lm_5`!WVDa2j*JjLJIhy^Xs1P|6#S#Zb5W@4=fMf3Z>Qt6JX^=5ET_+|rCP#r_#B6nTZ#d9hN6U}8vnkLGGne_#xyNwp`k=kH(yHtaU5#VR8S1Z;v@>)p7ue<XHw$?z7up|azn=P%#qtDLR}XW-Bw@DDm}^~0ctCx03UnhSjj7(xA_rm|ytnm8cb%K@Y&GUudvhtfF7xAuvEP5Qpq~IkaKkC(M}Tk=SL*!s7GMZrL{0xwpnGkc?{H6CfF?RfZ*Kv*(ZS6b?>px47Z)c|mbT=*Gj<|Iil0du+zq`|U%7EEKnNO@e11OgJC2Uj%S~AoNQF6?<X(9Os4yDoV`L}+!dbk3(t5A6!OK97;QE|rurnshe(wE6cln$>bDuH;>3CfdZyun#d^U=nbq48prL<909^(t1pJQice@6e}_{%^NyZ-~qm3iCb$Dc4@0$>aLEAa*EErPt1cwfVrEfMguPJgOfFm!=NNJ41|FQ85mzY!9qx}S?QTpJ-<rM<VLUf%sR$GWFNZL_;jYVG~x*fH=3B^=w{=P&D?;1Xh0&x`?KH_5r#Brco+1Ms;t>`#FZ6P@Zzo>L$kZpjRHKYq9N=R1w}*79t7{jIlm)j6$q%aioo!HQfu{i>g`lMB*jNv@}ywlIPWT9Ms_6ZRSbu+(Iyvm;J{kxTnoX-&^^V2nU^777q@r`r#*d)ZhA0a7G;8#5e;m$OoYC@=yd5ltaPNLgq<t<WHW0^OMB%ej6y1G0tFpHyS;nUxUYD(*WT!&U;4Uij={rk=T>f^sj>-sBub1%}wfcwZ6b!8?_S1ZBQD0_vXH8!2B6L)HG+_bfvA^{>~tR&kdD-J|yIwzILrfm!_1e9R#&EJ?YRm;+>-Fx&g~pb=aObmP3jDquHggbCl)$+MCsC@_z_$?Ihf90N0iW}PC;BDe1g90gZ=;d|ei)e$30Og=efb;Kj>i8wItz!D=7W-isN;=>LJ$==RW>t&Av-LI0nT9z*Zf}t!2=-UIoMch?cT~CcgM40E&hxkxs(JOlB-4`e@z|*g{O~*6~XMTO1qaft=AQUhPWT$R_5Qe+ik;y2GkAF1^e2Bryo&S2hP8(tj=$}th$1}o!zSxJfL_vVCY|p1Vr%g5{7*c;ZZ|_ZVU<joHp7RGo>f7to#fVHu{r1xfbeSn<1&+$&@++Ki;27NdN?m0@chbKa^Iz{PeA4p}g&X1gfsnGqyu{~Va|v-@$*Ff()+55Wub9_r?@^#@Lu@r#n^g{UO{B{g8kdVOKrE(ar%~ZRm%Z&nxmVNviN{pODDdeLM~&gq*qNq4_g?DG-FOah2>)ul=4sK!CKQN;G=s_>yN29%{A`SHHbb0PAF5Z`8iMez*kWpFkPm|h@RuC9OEnI3gTRdwj&c{!TcP!^!+|l9YOc>YFbfqZO7x~cI5qZ_c0qx8{N&q94s@sJ{<w8dZQ3z3Z+xESSZH$NETyABccKeR9$O7U$%FZm8}?*TBQDDe-ATScz!R0QgU5!zVyegXT{C5!n#gMHf-=ek2=`XyzJ1TGBaEzeKHvFH#mK5GdwpLDbnmUlpY6we4vdkyPf=M6CNm180$q#Y>4u-NCjPoy;wU%9A_h3ikO&Ym72<vRfUbGDTjQtziLgTPqd<2;R_{5=osGLDC6YxLCH`vO_O5=DlNh7Kz3PI8upU7v^72OexRAEOAxhjiZ>Uj0Ryc;MHfOj)fx%x54Dl6?;i{tN=OScQQj~j-OX>0c76)drM)~ZW1Kq2fo|qW+ZEwDLHUX4iiE+)1#tf8T>F_O`P#~Oq*L%wBAPWcszjsaj(=_lK12?swksf48hSuoD5CL9!mu=L3y6TkPhA+X`)a)kQD7yq>tl8BRPHlw)BdDyQb%Qa6pu10%&c_A?f*n#l=ry+W+r;nK+9GiGlS<pI;=KOb%wue#wlZw{TkXU5R&AZb4W+gANONg1)+VZD!d&(kOXB`Hd!C#ZE*!Wh%f&%%b=bs1b(-YkDG4CP>a_Ouv|PhqjTMfKkP5&GHDWAK)01F+nFHM;W9LJnqrIsKAsEt7V{A&=-uBckVL;!qT6$p1DllnTdWggrOYSzCvYKRRcgqv)?M1oMyM=WP^RvGJ!G>feJD217Zo~3ZW<j`S_FGw56e$bBmQJ<iC);mLHgpj5RV*tTjIne|-b9CkzH)@Tv4>jPD?@@qiupau4T8E-2&*OVKCHXP_nJN+W+6T$bk(_7k=fRWADP|=<0g-KQSws^V!Q(^Uz%9`v%f{{p4h~Li}PQNart+**yO+KZobb#r&N(0!m+NQxjEhvE5$bsK({VXD<w7|-;GVJn$%x3%O?g+k#6%NZTY~t`Dg0bWJ5^zU)Yy(aU;Z{VBZPhU3jRqyvQE{mg0DiMY>~*3AgHNU+?Gq7u{Jun{8L#InWLDmKJqI^ZABajQ)s^!qJFL=()NeE4DXz-I`xzrZv<7>ESQ8^XYDT^EPdUv*wbco@{Kw(DfJDaJn}bHh?<xW_!Nm86^xx&rJ7?3yuxpJNu?ftF*x35ruQCYm4k%_twujFbn5(>*k09-COp3t~axyGx=EI`!feNj;z)0<DSlB${glwN$-3~pCeO)-1X98_o>vqt^45S1ee$+`&tNicNc%P<|;DrowakF{>`IgN(YQ4{sTC-x>vW)hCN}X_w_27-l2cSJqCAXWf{x6b$1pyJd4KvH{5e8K~&v&g5OOL4_C77<9%<YY@H>=y60tSM?P3xVv5D7ZWSeFb<45tSRN<qZt1jB_x!ZGTMpkm)UX(6EHV@y=k1rx5mt2`Po_tY`Hg{mO=lgj>i`1zos&oEyT%yESL-l2zdYv*g!BKvJ$GInr5e6}o!@p4+V7uC-&ix;V|X~plnd$qbuw+ZA?B^ZAvg4%$C&rRTK8#+jUvRnmD<jturbEGTN~4~5-i5Bw}xa`Ff2A<@0pUve1fpI4%OOhvh*L+{^0YCBxv^`&#WUM8vYWWdkl?NDq6>|NN+F*HA{_vGI`jZG<6K(adj#O!<I(?x@i5C^{)Vm`3ta`wm<b#`-(6I>oXjO%s~+N496jJ5P;v=zx=pe5+IG~XF-EBge8Fm&g(~iY_+sOg{ah5z1;oW_YW#q<Nd!h1Rj_<kmGloEwlhk>hAnftM={<AO&Dp{|ioUxB!MomEzvYou$Lh)in2i0<g2iSxbK+2RZz&#&qkp&auF}c@}Ow2LkivM6g;T$*|ywU7vK<_BasOsJmk6ki#he2V!thR5t$<Vafl|x>)~u-zAH34CY=<!p*6)6**??z5a8abuea@*Z|Jg0UY#VWr!~%CI-bqpyxZ<`{!?@gnQfpL5Ji+F1Mka;Q%xp+xN4Bu=LPJAkN5zAQK>zhs-kLCINyB%LOY+4UAr@YSdh;aG>ift`%7IYGC9_b(2dm;N309f(x?3!d-z;ER_$}njAt24~%H(SA9{kha4Eg^eQ`u0Zjobqu(b$H(vCxA;AL*1mj&+WQ~zof{dXW%UPeco=gb(nnl_YV2HB1_gfqo5%Gql6N+^gKxchh1PPU+NU`n$*eWWI$@jbNF)%|}%n8ta*_|6TXY2gK0z+kedSNpLnqA_csu1s>l-yupy-aaGCxHFj+h0hNztczHK3^+%_BI5Q{aY4-$(>*Gp7jE3<JQ8Y4+z%2upUSmQv!5{>i$>j{%UBosXhd|M`o<g@Ur6@foPa6uaxnPOy*9-#>ht+QLL(X;2ao%W`$O8Fd(qG<z-3IP=S!Q?td5=Du|5hk$KZh8(#>KC&h0E<{>lIpuGLNUH_Rj)|g@ID{hhxhRlonG~?$bKp;FWdVev7n$+&xZwiF5PChJc2*HYOAFT;RHGK%7Ui(dVcFGV!D0Yy7A>RR^*mn7rNwX!u2!TYISApPI-+YK3W!lJO(c!GBk{~%nQ4VD0)Vs@F`G)oLG_syPf*Jy+t)q4Jk;w9$DSK?LT*j1(5m_w-VoksbqgNzA$hguY6as<zg8ihV1)`!Lcl86*JQf{<6de?O1QnQe#0O`epSMPb=tNMUdpF+~dw1`x>MX^A)j3}1Hs2@^?(xbdt7A=oXnAQe{pgGj82C+9J!n$~Y|Q3`xjh520`k);^hbdau0ZZbjKNu*D2Qnj0)_>1t}*Rd|HcW_K}b`7NS<>C`lI$uHpNkP$&O;Lr~6h&b`&q1?{h38*UIba2?xTdxAgUXz=0qZyr#uE_tz9_50C3*KF~<Z9E^h<S!CmN3b*?0Z2iI<SGM&KO&QsYQDIRtkJ|aB8oMuovQ*<(^j+JJ?-Yo|YTMuEsQEm!m~|FXJ`ZD&YtMXpX3#h4%keQFY>@tIka<I*i-fUWYaD3$b5xoX2om45$yV`+1y&PmfEw5RvS&N2A?dY}GOVFpHGDs!_aZX8)E3T!XrJwQwgVJ5wi<Qr#%ECE_nUIjrx&CjX&G=(Q~~Mil8tqUHcnZK>gZUzq0^OLDw3U|+pJH4%%}tps5xvZSw%DX^_By%b%=f&144klai)O?GFp+D7hT8<2*X-@{Fg-t;}rloTSDH$19y<A&_KZU@TM<;Y0RR*E24BAn8qx9Q6&zHM(AG@n8qxU1n3pkI1p-lKAA#XVA`n2&h-81Oo&84c9I837;Q~gX%ry9(*6G6kHC3J9u3I6&B#NuBP&lNKNH%Y`MV#8><_f>KDr<0BYsHUlpP+f*fS%*E)0?#ZBHI@AmlxNf4w#aH=o%rKgf<rTmJBns-{oSZwu_<@^Q_9?lCv}rp^ZgW-x830<8=fU~L#H)leX04*F-tuu9bAAu?=#vuv;#LGlB7PF6nDg_t{R?H%<_B<WkAPs6odIrt7V8X$xt&b4y{1-hok?5f62DbS4>o-BX!NzBR$F&X{#khZdHjFW~g0}|t;!O*}c{2yQH_9E*5B9cnL8s8lr)R2ercy<nGl6EvAu-yk2{;<(NnSL>a*d-odL{i6$MQ#F&A0|z>YV5<Jz!3eKAI!!M3{iB@(_+|%#g;3-U1sl##Ovg?Yu_DEY>**uLcR^N*Ub{^l9B);tivIt2?~V3^l@>JCLtRL^sp1=Oo=ZUWa_6T2?C=NASx+*w6YKixI19VJ_<A;XJv4cLCB(P;b!Y*h6C}=)f~B4JonY1o6STJANAYl$mNi6o+99+kD%^c!839|a+GM7(l@jsK{AuKsa`^W<i|m9fC9nbYI^Lb9J|B%pPhD-A)T=F{PnTJ2Q`n&F{Qj-AA#lgc*8m|DG)aA#*A=n*rx(3PtWM{X$qwGdh*t3V}f<%^41GmY%kkbp>HpPXW4j`FeNVem;GU58K5kg^s!tnk+%v^rmE8XYW(Iv*OA{iXZ?s0pnK^r-4C233yk5$(i|`aW>LtZxkG_)2H*W;nv4lBYsA5ugBuHG19UD|)Goa{815%RyTd*kPbBJw?*QBGu&}0FU9;#y<0{IEV>x-#7g626(@hRUEe=gxQ{Wh$mu3E^p@rf3jtY8Gpedj%);Q3x&X|K7njW4KKk@+K&}{DMpEe67G^CBqH|>i^fuM@e<fyFWE_0xJJ5?{eFPO)pj+q~(Bch%Rq#0vi8u^KSdh3%MY^IT)lB8c>*};Ye`^U2UGoY%b?2N!zw?Z#rGm4&s#P1dsIWPjJptnBHfv)khJ)!^9e{w8ve#?V$iGw<ayMh<TO%07Rv)%Ln6thvz2DKsnQ364qgUd2GzSw*Rb}ujk!Zr?ks4?C8z%&jNk`J|=P2)frHf^Cwfn!iYN3)^=1gQk6wR^2{pnHAKSHHQq2n09!=EcL;L2vW*sGq$Yy1sF1ydJft57~5L@n>PxvtEF&({4P{*q;Jp;`CBr7UkDG=_kdy>GpcV_nHCr9rH{Sgv+(4W}hBM=w{zef9EjFM1h|Fsa~Qf6NUED@(K-rnr?X7S#`R~fu_wiA1ahGOvv>dm_@aB-!JCy7d=48CNA%>HXaEufOx)|JtPzWt4;&SeFkF6_#+vpw&{6ghz5w)M1wx2C7Q&ZRLf$i#<5v!<?Z?Fu&gW7-N#clU|2D+G~cbwaUf&|_NZ-Z+NX(N^tUBorXY(BNqstP{2^x0UB1-ot<q$JkhR%4;pb4G8}Pch>P{Xdop>2G#<Fv6`eyCtEmLC}OG+nZm}+AJ3;@VfWdqxrOMFR*q*5T1yH{m2zus@9-XS$MVEQ!mC-5(%3IaH#C5)Mx&yq(n_)w=wEv%f|d0wk5J`Xu?4E8|l?1KVfvuu~T3%}UNKrp0zCj(jMzz9<W`&%4{;{2VPWsmUz+^xhrTc^M{18ij`t*yYkVFk=p_?_mC`NxB}3~9C6fo+20z1DzlB>}DOXN3c?Fh>N<C@@`}I4~V@Bst-+C9$UQh$_DXrX7u}5mwt7*v2u-<?m3U0fOaG9x!AqFoZB^_p{2U6SR{i<zgDxox`S+bfaN3PScG>TP5%d4QONC@|55B!!pkK$=2)@y@A{iL8m0f-`ikthkPFLwe(`AmJsr_RC;@RkptbJ)$AP;SW1BLDA^O!%_GqdVG#pEz-pWc$C#$*6pPX?+z1w6gd!iLDR=^OuTv?4JGtXPV^rQ0=$eK7+*nCputtn+_D(Y`WLP0$(;J^tCy)#)L~L5uJJKkK0u2wxGgOd#*EmN~X`>>Q6z(3WzpgwPh%kdTb81#BMCO@RI?<~G31w1O&^lXW<A4%N#TwJGNq`~hOi4=t3IvUmX&zC?pj^KclGYwMFpKWR$sGm4q>AoSv&m)&lHOv|4e0b1h+9ufE7^2nwdlpbQ<J<+wKh~sPM?L^!1qIb6a<)AT6ym*R>)8UXfz$I^T=S3%eucfcPMfxI&5b%WMK(Bz(6pgttt?y$$Y5_FhZS@L9HD|<w1n?buLX}D}<U$0e735LnlKY0lt@1@;=$tfT1m=l&-yZGaMLWI*&*pgtnA&Z-?D82@vGVZ+bi99606%P~KP#odThc%ig8$t05l0_0&Bob6_}v+Z>v*Ofm4a2L%N}gO79N1&~_L1e?X0K;K`-R4~ixCcr$LfW8q5+%V)>Ny7jP=z0RuQ1#nTF-spLEf1u4c4#&#1lFS1&0qE3!*`2eEp`^ClyGm}+>jAF7ox#(!+|kG=6e%$4s_@1eNBZ*888DSe&=*W8!}@1aI;t4=Rh}hQn}P3JQ52^ut<uaTRFh>*D79%03ipu>#u&ndVeQCY^~jXc_0pch~&GiLs51}n|fsF$P;Y81eonmhM@-t6O}aU;y`zzjteZ&k^m!gaF*#%fgvEXq@649J`D}~t#wn?Yun!MA!eAQbyZ3wS!lUx-ZdQ}iAfXA9OybCk8)Vip#pnc(;Ix2LaczO`hZ9bvl+?IlIiX%9OWJ#d&f-ET7eMkN``#|)~r5i3+eAC*cyP;L2u%L3r>fSJk)$=`Wi4D!LB?92DVOGJ@70RC<RXLzby{LwuCHdlK@Tq{2m9wnAR`;C9Mq57^NQ4hYDiylI+n&U*t6~Aiw;`<QWp6n`*7RGD<)KbcqlbEBeY5IEHO#nYAFmT$YT$%bA8|EBs}_dwG5BOdqfX8|O(sZdNLrU{Ok#)%GO7*vQ?i@u|f)r}8LMrZ$^FP8KVfN`N7lL>kDWK<rt}suV-RC2XBfuw0`8a~b<#qn$Nb3>Mxpe=-3E@G_m<c@B)R1eEf|LSPd}WI}F_!D1LTBRT9yt<SM<%fWrmi%}Dx`zB8(%DZDg!yIPH8lhn~b_!+Ir!N6Qi@-9A6NiQd`De67QvD8*jUguQO(|`lA;>;>hztt^*#)RZ3j@NrE@g$n&3!uO*buvAkY1t+gb4cc0gJ{c&?Q-PDtDdg4hNb%$J-_aLW|gBghri_F>FYlLOIn(Adp<Y_86uRCzoGm?NAb+6;-0{0|v?07CfU2rO#?S^F4wRSld;PDTP{xwJBB%nE=sc^UND4YV`+yv;)&<3s%+NV#gbVB}%{34GGi6M*4nB_dfd?CQ~r6#cy-<>CvH}D*@ZsXwZXn!wUm!xZVG-kp|DSQfd5bH4Eet!F+&tjJ=5)KFY|gPRqxH0Y>jNyg(iC40`O(=lllAKxj$QLapX11?I^6(m+svk$(BnZ=2Nsp^3%sK}$dj1fuC#>*kFQYXF?N5f*P?#2-A17fa_P9zg1H6QH~EFRHCWI#hwJq9tta1c-$kEIFD0LmUB*e~rPy&+ca-ZK$wf{N|IJ_t;QgfBo(k1)}?U%@4^8)Pl7iw!A>#O>U{?90TSub_Be)APgU5DN@PmA&}KY1UPkR8m7AT-(}++V$`oaf7d!Lav;ib(yQ1o)%8APC$(X!cb6|{Ji{>6rKUv(fdVs_;3q7J&@k1tbrZAn3{zc!Z=PR-n801@Xqy6&D6!lkB&E<&%O!$HvU3W|8%c!b3){J&t%`a$PFqQV>1NWd?640DOc5Flc32X2d5bm7QJ}r+o?bZ6J>;fnTj~TDLcCv(O$Kx=tM1(q;}RvnERHF&{tQ1^3$reE?Li!xGT-9tK!eRrCn&sKjc_nvp!4n1b1+!x4%Y4_G(_gk+O21nkjN~(08bw&5DsD~_ui%}KZL=TE~M;eSD@?g&M#1}Q-OKxB{#dwfn#u8GV#99@S-~_`;5L28eX*Y;8X%B1u~Tnx<E{}uK1X?Kq4cD;W_6axY@ZFXUd78At&o=Y)-ME!t$`E7j;w^&}v8C6xdKjd6Xv9kD)-|SuJauM>?kNB7WN(VbdWgT2diJy7FUFH`abyr$87}(T^Z(<IwPzHK9$q8HR+vT>92nFe3mQkA)Fd71ENQef9_n93I@NTpI-fGjy)IL(hEV@Je=pDAOnqDj05G+q;)+v1Gxkc$)L1A+X9qqV)@lX+wpz%U5;JP(fT!ew{JsL(8_kK4&U~p&`afpo-NZCBPgAM|f-#)HRgG0fWoT0O9m2X`cZKM8Q_-B!<}6L~oJ0$1HM{5|55Y*wR=GeQ@iUB~(g0I`){uz@XKf6*oDc=ZHERL>nOi#^$1Ur9hK}<s~^G@LjvJ2WcfCp&`2pW5i=1AlcPJm9YfY`#aB2p)BFkoOpHgP;*@j4RNKe0SsQXPgnWWn&4GqN(7QQ&}H$ycuqfT*8KHa(wvGN0Tbntq$cS;o&eqRv?2N=MGAz)B4+133BH8b9#|zFh^A?1ShLa;wX?_#8Warr(3ot>EP*TBUA(6O!4Ufh3u~yePKOFL3*UEWvcr;L3lse6K{Bi`o46s1-Gue;u6lkki`>rQBnJXN?N<9EY~1@RTSCLh)sy9+L`B@f2(1cfgf}$afzk-ev)zf|MKAgY(4khI=@}E5%KZ8=4G~1ho9b4_X>=koL5DJxj#MDZVo*iM1PGkhGnxmDusmLXj1rsxf$6(UFLnXuvUc!C*1}4DAZLGIlwi3&nzxV29~Kqjzj^~OIbM#xZGK#ta4^hO2f$$q4GY~js?<G-uy(xndPpw^1-d+i_jw->5-e}c_Wdpgx|`vxz!aGj7@)hM0c^4?Kv%6lRHMx*s;ea@K>r8i){;FnRKP`l0PdTu!>`vmpHFu;?24+yVcL9#R+dZZX84qb_7CtQ0Yf6^Z_=oT0yCIT)krM^LY2VyxK<>QnF_JTJ!O+8zz{n&Z_H32%>DPU{&P?IXD@W8|IgEA*3D#MihUs4Gi)*qgX<y@4zq6sOGWQ_>2Fhi;#l`0s0jn^S(Uyh7D~W>iD08=kw6uA`(xYpqhReyjqVb?H&BChpc`UF*7XXmevi<yM4y7yKX>Q(FzDVOBwa5M_({83{lb7S0v~Jb=Lt3fSgpPMi#i68iFOQ(C^J-9T!iJ+MTn|xdsWZ8W|6b->KP{pb#x|YeLy%RK1=Ft(+|r5l~fP@ln=|n!V&)I%{F@t;2~+Sfn`@B?6$y4OBDqfll}c~<Jf#v9<Q2|f_Z%e#g!L5*DsdfN^RN21O;LWvnsJs3WN_EAE$(n2pxH0{864qgw!C(Ofr4H1PHoC6^}s(Rk*GD2akz~5^c#n-=BiC8y>?CN8i*S3v>tUqw0xMM4)XY4tMGSXSgVLx0Ku-F?XKsN7H3M2889MBJ2jxz9uxS$T<D)D}246)8A_xaFlzjoE5%f2xc^)JfM&o9EnWD=yI{M%(i#NYNd5+w-gB5MMRBQ&@nQlrNv7L&2S)yf$egu%6QW=r_?`>knW<*NTq+q{F02>U-&Q?5XA0}_(=A)DVIIH(wM*9Ool`w^-RSQ-%KFuR!wUWppSrEeZ1gV`pAtrUZ7Fz2)Qu=)R+SU21Z)+fvyv*sO>lVp}-iKdn|nzVf}0JF>@4{%aAecJIjl;ug1w>g)siPK22t1wB-TW<<3UAch0?IL-QG7(<8&+V1~voBkcFkIUMJP8q$1}BtlU@KYr@0dVt9Bp(sP}k#GNFD335fVJ@&gFd9!b%EVZWmd0F`M_{)}qKR5u88qTW#?1$G&(I~0%Y!YYd({PPY(xeXm6}DBoHXW6fDwMo?Ij1s@TYn27=gM5Y5ie@wTvmt8qe?u5H9cMBhTf4`b4Wco)N%8h}o-dv%){jHRD9-ApOH2!PtF#(&xyB<&401cZPl#Sm-JuPd(I3&PWsZO!*9$@+YZmad`w2O(&i^2L*~J7r*@^0|f41lcQWis&VE0IhQ=JRaT}J1L6TR`1}-0I)hR;VjfmL*yWE>I6?#Z!x@9AaP>#dmxNz7Jb(|a&GnJAMHw4uT~7gKYy$YAx5NCk7z6lPBgL%r*wp-A{chEo6bN?k&OALlV^er9k^Z-33WSBY_3_obwF@FPDFIbAIp9F|CKMfWMlXypB_MyAGDu=n%#}R4a)T+*NECluQ(zt!$T!mommX~B#dGygQdSZY7RUFPrceUJ!malG1qWt<^TTAH6_`O)K_<PH03l9Q_N*izEOtKEzkz0`+}m|=T7#M?LuJf0xs8t5YarF|`N^~CAoAT^Sf`g}jATHKklcMzAUM5^KO_b-0ze2V>Aa_mKx7`$G%0xvh?=Up@gjX+?CQJC@0OS}=xsk0IM8TCF}{ZajRxL&jRReGwsz`$M|Vrtru87BK%_&`(1ZX%_*clv9$?<|{NZJlP>Za-Uix)|2J`)?XPsix5)mL|Re7=LS^QY>Y!Umuv=}5dJ&Q%YfyFywR1_7IXF6khly9GLU>4|wo+TFt$Z(@Plo(5<#YF7P-&o5e#*%5dWNE=ljP=s$k^2^idwjn?jIcn^`k&kKED$TAs$EAZFhU@sD8#6ss$Iw)Y7~gMzLj2eiVZ&MoxVS44Jrk?$M@}$XUSy)CSgp0IZQF{ZE_%54>TB~KsR45jLMr5zYy?Gr!}q8N8m~n`F&RK5u29MBA2txfdTe|rzD`*<T+%Dn0pu_pHsqidL~gI(uzC>1E{CA*FQajk3y#tPbxb^b|>&T6?OVT1r1`PbgF}~cFT8i9+UOLqf435ywTbeqnJ$;mVfJwvrB=7$kV<XXQKt~qw1jTU2|ZBqeZ%!Ccqe5f$}wiITbnd-X8dvj-hqYd`TNqpmcUON}kgZ`$<>#Jtq$`HJ463whL5Ix9*l`EH*Y()VH4=O9QK@S1!Fk_aZsi?k=2ApmA_$&4&U50QTN_Gt@APvSMeS!`<+#krmT(XXwOcZQUTJH)YWc_mu-?O^2JkRk^3SwL6N<AOllQ4Bzi&jD&8Z&VeBal6Pw_?Zy?w25ijC3}?~Jmg%LG`YgKHBJ1-lG>`KO$CU6en=eYqNtrR*zmwXXS@erLOI!_1fOrqxh|U-LHY{lq*MOffU?X*x7Y5Ze!#>PZE0$POI|YJp#@jZ{AZ3w6B}`x?v5*f#pHt55!z~U3PRzN7aDmk-Z+od_`&pzjwLfWFn*<0on(NdS$)da4K6q>&tx%vT8KGxl7M;_t&l@U}kwxcJZdbu_pz%F!N*w4~1Ct+~&5F*c94JKUS%Ki3eq2+-DvQpk6!i_xRtp5t-a9?i7`q{hHE3EE%-Idt?s2m=X!AF0F@eY1e%+(ug;_(knw?gyJ-VjdWanE=<9#WwfyZ2R)^onYnW07B{9MDbElFqadfBW|JxcWhv*-_WejRonkJxMEY|FR$3kOE{8Z45OHR4O3N0cv~HU5BT+I;MAAlA%v=H56k25m3T^_DY@`Y3}!fsoMIrDmG~p@r0?4+xv}rl55l6zE=4^+hi*Kv9i~2MFzjcReRh4$2>H8(P&yfiY&#m|dSm2TV>L&5x4PBxkCGzx!UAZ2`3VQfk6Ei%yk3#8PcpbgK09Tcq0<oT|ZVkP*N-Iq3z;ZyfNxS`SAwXOcDEmza`o_Z(>MFuo&EqD$g8t7Q(%L4^?OhLHf>#v!jW-r)g%uB7e<1G@W1gMpj;W5CRlCZN-^-m3}zdNr+MjXnb2<Z;2Xn6U2etmJv+F*M+2x*s1Lh#tDov^WrAtX0p{gEyIUPA+j^7CE@@YZRC_a<1Hf0B^E=d7z!*C=m6CJfYJpl$^}%reB%1`^O^{hRh<5QX81R9Z{fh%lPSt49Q+&k#8qc7AczBbUKkFsW)Mxz=1J3Lv-E+2v=rR38WN=v2_}~Q=nVG{50hQ!j<{<`F(Ghc}D?%X;YRq?-)DyJmTBfFh1WtsRo|{BLsfZ1%g@c#S#riXOSA(TPu2j?oogFv-MEpz$}z+QT9(33oX?|qqj^3Tg6V@d4F*X?}WEU3WRyTs#8)x){sZV_xd9O21~?^t>4|r?j0VF!p<4OV@a#%$zeRIwK)CtYP-NDz!3UJP@&-*#-rL7%i5!i0wJ4vMY)VQj6}&h(qL!~BT*VRel2of1WpH)SI*fs3yak8&!NVBckxb2@Ho&tbXJdj9|H%YYVVN6movSTH>PPtS`KSZ`wQeR+U14dtEsJdUrAeG*r?}qLYF1^;J~afs&ADuED){suW+FIrynP1L@sA!_xBblQzeJ8`!aQ&^$-Bdbm5_Od`W@eT~9uLYn>Qii21wvIS0nL6#M;m?R0`1@03)CrA;S94fP>reB_YQqSD;;Ee?eKue+XE3bCW!qyBXY%tFGUy|+SvzyLT}qrA!-1}s%RbZ?ad-7&qN_`V6u;Je4<{z<Dol{Wa1*-M^77)y0GE1pvZo9{kMd4VwscualjD^qM1FRwa(O-Q0OHatQ<InzwByL^^5TCvHs=tJZ+fP<pPCzEf@nO3>`=i1nh0l|l!y=p(6vGsy=lA_Nmh9CpxGWKIeDM`>r$vFH``W|-NyFyfx2Lol|VS{dX9ebS*dbNTHtWGrF_8^$wDIHM8Kn?}-<>2%Fq8lMx`>j|81X<@~1V*nj(jOp0INGdbjRc4;N^;(VkiL8h6>Q3(td@Q=ziLo%f4=hFp3?xcq^}SK=1|F(cgq0f{PxE}Yi}-X&4FE_5Aj0`W5~Cwo`VTaXMKn3We#*tgtJA;PRiNP@MF8W%r-hwMYhY75-7l2V27%&jy~E7L#~P3XnZ{Y*F=QdXn-VVh$cb_D3&-78FgxaQ(%mdl-p?z%)+qsCRX?g%cB*1Q%GB3P;&g$Xn0l_G$d#hH>r=FGnK^68|o<MOa$}p-D9Ib1XJbeB-%rPW1tt=Iir^oMlkQ5X|-Jr`x~gTbM27>1L$w%`|4cA&eGqUyvWa~+-p@KSvb&(xHs|ky|~T7u@u}=+QPv`#PSfolg2Vea_yepau}nPVcDkco(a8HDd#C?!kRL~4>dMa5Y|-LD9=!V+S_FzwLfJJ!<r&d#@eMPK<KAA)7fcIAXNDzuhA*|>P-CBr8LSqlHUl(Z;W!j%A=uuR1bb{lNI~{ICmFLR4ms{3<|t`$vpG)0SH30x6V4ni?oR$oFzu6&Y8I5y~mS7B{&h$5v~YXnpl$FU0kK89QmrzszGx`e|*pyZP<VybEfFo)F`&Eyh!RXWuWz(cp#Kwlf$}ReOZ>h&0$?{Z}OIg^m7^FvC^{}OMB(3shE`lp)=nbM;UGDi4_ja;TrILavsV*dBiLeVq8}y{h9)E8M`|EDq;rlqUK9#en%dG<s}bMV<Q7zzD|b+7#LxC>W*fBmL%FDRC!T>XwG_O4`@lfk7XX6%tU5AXd;^ep}+K!_ha(NvEo}G%4NtbonEPyEbF8qPZ(z2K;Op#fq?3@F5G}&w=kDlkekcc2#4mI>h$Em0=9CQyU`ioCy8|-d`>oOF&@s_92FTo;ZF{9U8(6qj>@7#u)a)zd9!zU5oFE{-HQh`!X8DMl|00^9_nr1H)%(NoT+l3JZ#tKj)JNbnIBEsQD6wde(jSJ4vaAZTcigk#w5g6=7iLoo8{;(Eh*72WlWI@RyxwQM`WnbjlbFL?L1Q;jA@15MA#sHVS}UG(VSh@1BC+JGymnXH?zor?$J28<~g5$1lF6H@&fbbJm5gk98BhCG@}&44*f?xT7{U@j4~K!UDz6$)QqqL{p3p8=F~^<SiEMOs00YjhRa{ClN{(K3~!Ef1}gg^;>+PNG7AV7G%{W8Rb>BYiv#m`Iy@~>ATo2VHDHQMK!G_jvLh^k<k7%BI<j+~{6J`bpga4sBZ>2G=cv<o*EZod`@NrK`Wq-id!-agyn+)Tcu{98KAHeSq^XfuQvyUjn|=WWx~xNSQ)>lsUPhRPmyxR#(w2E(q*YloGXaKJAtzhUyLwRwic3W#K+vvu>nzT*Zt;l#n|rvQoppYnQy`q#d;4tlLJft;kallgIncc;YQkn*;y};^s&&UFN#-tsLqiIY)8xAJ5lD-S7nr?}0I}{zIwf<UdnAo744qW$tMYuIKTUzId0m)nz0Pu=%WJ(pP&=FfA?P3jMq0WnFfbdCP`nbLy8#cIjE0r~-AR4A;wUKo+G8QL1eil=nGcwUPiEyE3D9*#-{*W^lFQgt_ZO~cWVl`ry`$$e)kb~Fly_=HFqypw3HrZS3?l(Xz{U2g2h>G;t1#tv1!7EekFgCCAXGs<bCi2t-qR>`0t5?=o-F8Ievka$+?Y`=@XekaBogTVdL94zSQFo(b6W3~sSyKCYj<{E*+=Bs0;g5>15e9GNa4CEjc^oVp^W6q9_W>U&6<P_RD9q-_iVd)VI3$EU>0+#L>5MY7%(Y$Hag_*+jpld=9B=z%Ut0o_kfu$GVZDZjT&s)aezMn`H}rC?;JxF(rN1?)ilXs7ravzAx(f#ZG7js7qh73KBGQ21A_hVw9Cd1oM`zuiUJ!s`Sy_l%kppzYsgYcGW8Mgfa}NYE$R-KVyIu9(ZEFZ%qbJ~R3L<^OBd?3G9Zj^|HH`Ofgjvmd|_P%6QFyFEFO3^8x}(~o>}BC0lM3$R?ze^1Lnxb{LMDPBz*D%qj^!eTu4{QAo4ltsg51M7JhY`)DOZeep4rd1Cd7C+CSk(gJb1%rp~`Us%dK+^}sJq+UrgBVR@`xxRypG92kMV9HaXw5OS<{cZ|KMK*&!?(JhJfBtQrq?RIAGI1uZ7dpidl7-RP*h5}+zf8<A9GAQ$XU+{RukQ)~h-+M{8x$)1N5exzBTeh(1u>+ynNaDC2^KQ&moe=I!0(9xx<w=gpA?LBQz=3)4`3#sN5wHRL<;<gZn>-iTKQQ7&<mTeVO-_@k&`03@zFy)M73Sg-xv>%jLSe|%G0Pq%KsOO`MuVLSgcxS>VIv*A*kVnyGKBe*08wbNyHcSW0L+v3Tb<jKQHH2bTf0Whu=j<KLvOOltt3;>v-Dd>nE?ai3(ystG4aGll^SQj92tR8mndtt_mE~Tp$57Xx^pYYXrS+GFjiKgfDgU*R#du|d~E<h{)J;6Rze~2{*M3ig+ujb^=ZsAmQ+2JEL4;oFFc78%onO@NtJq18^Xg)#k2m9^uKVyk96cQXhwhOHyc0TF|;?|JjVe_g-CSk;fMnx=z7k0Q3((dl0|OmB9)>2QshA#q%w3)n`+-vpc`9Tr&;p^IEJC<89qF~<vUt#AJ7Gh+U&^!`3sZSXtRH>uu;vEOo&;=HJ{Z1?23))0gH6lTE=*mP!Q>zi|mTd-Z8fpGpI;fTWRkxdje?~@{1f5BEgT}l-SPuVB51bAWWrwoPEG7P%9X#LxFJj-f66_pRwtbu0&_Gzeu`;U8ZWE{6Juj#r_1Qory%alu{}pDBhDS`3OfHMyH-iJm!de3RPo1I-|hAkicj(5&0BKo%R7uoSdR?cX(zUi5Hc6>tdb*p`+Td=bVEumh|<~i<tsl!?|!vQ9#2=Ci1Uh-x(|j8`M$^TL}=ul27$mXGrmQx$ztn7@8_Qx9^z~Xc`&FUAC~ufg#p@)*d;~JuB{Kc|-)cAic>~&#FP;QEBc{f8juvmo6nv{7`{tTYr}Nd|Cf#fRvP@H}7fS^60M`YD(3&(v|@hy<UBKY##`W>7;SHB4^aky6Z<Ah(}CU#G)t=<SkD;);xsTI!8C2BL+LwKa{<{n8RGb!WIYSQHjMjJZRGRhKHHff95r%x-H6#IR=r?P&$>zZd0{$JN1k1QCUS=%k|dm>agW8_QO=&Yr!Y0=#S7@k%Y!@@=E}}eSO}(8(wjskH7^cl05gXcD)8jei5MlIt9A<x}#lI9+?2$*wtN$9)tnXUi8CA1Kk9evx1crh&kq;UZ5$4<kFf67DlMVO4k#h8|q#^>a6oI2R#9qoYN%^%tDQOZ)bu7G0)I`yl3kj*&>Z86~RhbO!Ohf{!g&R0Xy3F%tC-|0p@!<(;NsrF$=z5G^|K!76n*vFJf-3>1TFfpdP_Op><eG8!+T~l#894YxcgjJYM=ubD-<4PF{F6m0|o}uuhT*&~<Enz0pe`K$?XBneI&jbeHuk|GUV@ebe>7bixNeHab`3w8014T|S>izXH>A;C(^c6W?!ftUCz8d7Z9spnJELXDA&jFl~8HUwp5LV$@a2hY3tO0b%d*83n_<b8+4JSmnSx1U_}uRS#sGgkaR2`Psg2@aM*$vPYBqBRq$Vm8u$WHi51H+ZRZyVw$@Muzf*$|638(F10KKoKxMzz?8Y4QQd?D=w5Y~b6#K$f04x~1MDH73553tHl|?8D~q3*@_}hK@VQ4#`M{K#j~51731s}UIQ}P|iOOOvaMfeM2Ve|LO{8*x15+C=;U3<9KEZ~j^T8VjM))R!Nj0zRmLx4qr!`p8M@&_R#&XGPK;pB#IMbRPr$7jz-tV*@=h*~9)ogF|Kud$kq(KVttNxo;917GeHoo3#PaUL<0A>cS_dJFd7Q@P~6QR%qh@I=(69*g!l<<}I@i_&;iB(@`MezyHaEW%NIWR(V^M%In14!vDOs8)IOzCNZrB`NAVoGoD>kNqTs^9#2!rY&n!!)89n3P`fr$<TY1tz5@q{2bpRRaY2Zqn<U0(02hqcP8cE)AlxqN*@--i&aS2z{o^TgI5+p6Nhs{mOCggdO*o(i4`EXWneDJJvHI0lNOr{2jMHjOyRhA&plBsQTC4xM!V|5?~I7r+r+cz#QtS$U!7iFSQ(<<!L&ga2VDbe21G(&)4Ujt4F>7+#R#}nx;LWkNmI?F+UxXm%_GEu?R90mORf5gA9`AA7^M3D8O{6{vuxhD0lYs%_g)%<)&<Rmqs|_u#H}&NoflKrXTg!$;*PnqH>-!KCc+YzG`oN{LAW{-};yB`?5dm3xYg^eEPp+*Ia-C(Q@JpE(-+0Dc#`FeFeIc{qm@m2L*y}b|SCIfmv9&l((b69Cn_cIpx4S5;6y>p*SP|E24YyBiQ3~r+qX@Mp=OF!S+#QUDXm`7Td@7EkXl?w9(mqYr5Lre^#b0t*r|&yqH#77ydA9mhOkQInYN?-)pD4Moy#92!@_swLT{~(6#^XAA0pQ4ve8lN=3sM5Zi=aY9A5`gk}kx*ASXMvi+el3pB*4wD!{y^?E|AN|SqFzz;Ul3U=G!PYv*;%o5xg-G!Id(Kh=q4BAP96=q$87_rmXA!F@_sLrYLUYz7WVD*)0SUJQJuJ-yX8+o{by5(nTWQJJi)tOlI0pb3ie*7--H&cWSa?%=g=p$g)RW7Ml8XA2}@woY1qBcnXHOPlyEm3k-^x-6{%GeS58-e{}?d@y1_kGL`eTWQ{^y(2$d&on1{H*VtVu0?59z1(|Qf#7oluir?Q2<lgJGFP{e1ZC9uTt>rl*o-|sLS%c#(^Mg@+yNsff=OUFcB#QLawqu0%WNGWkrBAy%%E5lmeLr7-B;s0a7y~#6Crxvw{zpBUfMllhkReUJhrJ=nrIlKQQusz~ZX$RnNhX9gAMSeE_>kV`v3A!Yaj%-b-aBft>)cr;SE>7!b~Lslqy1r$A)t)#R1gd;xuB@L?3_dKJ6VQs2sfuJ!e}&l*rAKzGYE&S+g`i1F{F6x9P914Zce^_gSwvxoAS*c}7{EHHqf(mg;IOBRi&^u>Y<m*gQ@>m8bQQS}wpD@}p0UY08~V;5qf*5H-NXd%g^AC{%S2yO~mj2B|STe(}LbBzLX89J=3yIHBx@r4dT6mM<cT`KL1OfW>$mF@Dj%_lgA$3{vUQGMh`V5&}@*!x1{TbpEZLpX<(wk67m4NbFM31;4Ya-e&9H!nEK$fx>%?on_w$yzZaz%1Urq_egHVGVqbyz&O*ps8Q`mjTpfX|>wx1fShJilyH?cQ(pt6O6rgc}radW-@jquzrt<1v|1htI-8AGMH94T4|pyFmF6`lK`E{+z6)=b}f3EqKR(>x~9j|FVBfHW=ZGdtFYQgRuDfN#!Qb=*2G<bP_6a-`Euz>q-;nGGBkxheYZaOfssuU$W*lNi=Iqq=;jrAlaHw}w-ECRVjpln#^e>|mn57*fvCzq!7m1rfVinjCl3xZou`YB92lWA?s<~~O)mmgAsAveBIU=iSZj#gh~%rexr^P1^aySgC=g?<Q~zo<15m@LPM>$oOH`iu-C|Thr(YzB%K8H<Hn6GB68kpn54=?Fl*%0F+K`1cjzV6R4gv*2bEyLB$Cv=!bpF~N_lK|>k+x4~NtO`15$PTlw|Qk4uOc*6S;^Fnl2Ow~L%J%&2G^pV>XrA@!pw=dZd~p?LfzBxaXms)R$gGm1*oxt2@$Cv*76}TO4yP4zQ{vDm=NhUYm^ZcVnU={pJsj86JQLjE?diG4$ML}N|hOhI~wwkVF&I^el^n`a>EUCFS6Fs9~#59d?M+Uyk6>~ZfTNSiLy&mAA*Jby>c|4d*`>zF#*+w^Q8&u%~LID%$Tw?u~6=Es=a-{UIXjjmddRCSpqcjJJiT9$*TS_%aRa^b$|5v;9sO=7aC&hO*w^spV*S$`GM_6X?{Ko;R<L!yz(s;;uRnnqnR29x)CSI1?-=2AQTMk=`yB3_ZC<>{Su8V3e3S7D&lJt2zx*d*uiyS@;s(xUrJ-RDEfhE%+%{W!t_mdVV&|*BTV0PpXWLk;~WUN{}+j&av-M2XbDz?d7jSBhpH7*py5y)taG5tc-Z*aIj?gdt|^*nj*#)Kf%f|y4s_cWN^4Cb6q^8D`|o()Lq3B_M~#OUAJXO>5<*GM!2x>>NC>r`X1%}|Ix+ZwV9raLnpx=)rh3%;WoM!SUBC0QK!X7Sbo)|>fW82S+gAFJ5pZGY?dXT8;$CLm>=U3Vovlo<b2-A2v%6L`b!s6^B@rp=sYOOw@O(*4QVPVyO+D|(bYv4gBjd0{s6MFYAfshRs6N=KEPLN^%=GDAq(Ep|vG>#WF%aP_mQ-bzZomjrMk#GD^by##=R4m89r)YW24hPDSQHqc8tvdHH}4Bx&_?U@G3|Y0Gh?1r1&IW0tN!-DfgpBr=s7TAsL%P}g_jD907&_y3Uo)HIi)kkfJSMi-F#r7FUSUdeN<947v&M$fJN%zDA3$4{C$Cju2x9X1I&RI2bC^XU>=0ny}KZX?9Vg~bc6wEY0>6c1K3AVJa;|<(5XvL>-Sv>1VehM_MJvHzz{`y-yS$HB5HUP7z6u@>#IkQ5msf)yMwebMddBw-tEy<1<G66(~X~md2Ew*qz48AW{^s$kvay1++bmXTK^I1WVM>hy)Al61EsyyC{d><LP~qD@<K&{BBP46{OI9nNAA_rEl;$T7t&@4!`|fy&sjAFhs64m7{C+=JQiu0z&{L`>g7!@FvL#eH#98?goN(IjI<O<83By%bbj4Z#&cw3ecl)O)ssO*>tEa5^8y8$cAPZr8=3gd__zvPP+$yFgnCX;U>2K@)cG$$y-cN|2N@mw5H#b{{XUFf=tK1CF<jfpLw@;U1Vc6QKDOA0q5SjYA&r1XM!~1K^PRdgBjC=GFvHVFzzD<?`PG90F@4@S1)Aa$bwA06McA^fM#BY>X}=@ICrltBB3*T8ygI_JI^B&@i}XZNAe^V-qH+F8lrh$1t(i9X$Y0@WFGh{m7w&nXQi>GbP#vWRyTu4lf02Gw7DNXIp|fFMl{G?do(}^~MCb9Bn#tsSu?dWLHB5>nLWPj-=RTEPh)^M<wOaN9u@^IMaV^jsmSm?IDJZw0Pw=6_8oX`VGEITDpAoBz7GNHMT603zKpylc2mNt}eHf<dUp+Q`2COduvL;jtg!G2E7Sprr!_cVOexSK11;)5o1bA{IVUUzyNCvq6`luwT(;k8hrPK}eNi7x_;IDH@Fj3?{d56W+6JJRA{2}w}!4GUKlj_U`KYn-~GQS>Y&`V9dtzwk>5K1kRp;90^%RB@VLjYd;k-u@*Hg^B?(se4ULmq+mJ>THlAjUxC(ly`TF(&VpuKE6s(Pon#I(ugn2sxsi8{ZWd8&cfUP1*>6g{2{DJ_4bk+<9g!G?Lsra2gwlhyvxn2rzFn%WihLs!a?Avkrc8Vhpyuysv*W;va^QlU5KHV+qQ@0x{zfV-7>qV`yq3w!$?B)aQy(k4C;#>2HjVA7jg=Zs}GHdJ1$SloK1i?{OoPO5%Dwp+GqBg*eM-6beM?Y<e>&5H9^WtwW+fi1aooc_%iNGM7I+M>;C<N##k}u^3|kjA~E5UbCS>A5tnN8CyR#`Hq7J&l<sehXBhSU>1PX(TFiIqQA&EL@`#%h}2r^_L2kL^ws`?XMuqGDnJPb4rd+cLs^U=5(0sl<`DQ#y24VX8O~DO-hB2@ZbveYA6Fdcj?CQ=jeW(K`;f+QG}Rwtx<KneJinMRT;QV#3N#jNySmOM0+oJ56_|Mm@ekA6H|c>%fw4JzOB|Sm%(oWnQJ_o7FO)q82591n%hR2#ww9-cE=ADC6%HKD01D7ez>CR4rQ;RoZpOm3Y{ub+Zj3cdnoSov5IyW5VsSCTVHaVigc;902MHc6V`RCd*wip3d@l-wLZbNvePuENSV**W%26S-aQ56s7=^e`$`R;*#z;?1%fZE_MbQ)Oz?=Zx19$D2W*=hAY4vr?sF0dqfg7|u`^_CQ-{#KJ_Pv&$$d9Ic9)=_2i6v@BK+#A44^SX7?dIC!^q|S223Xa@NyW6{>iGy80kt~iA$~_=y@LSx9Sy+)Jwf?`#CnIP<QM6rxn|+x(+D$`w=>4y*8~r4JtF|Ao9_9f$Bcz2gZhFC)bayoUhgiRyo#Y3V6im9O%G`id59(jVyp&G@<QW@0<o0kjeQkV1E_Qlzd}v#kzGy4P$1m3k4oKVz<kCWUDOSYUB95S)9jW~O2lKs+h6inpUB%6ngtE?$4JK)AdTP0hGpM;QOPk1bPu?R6HPHvpj#a^Q)YeZ6JQ>wIDGI0I0hfX9Ukq22`-@*2%00)3LI{~ActT0i0WUP2w9AsO0=YHzseVjdt*P=(+}2+ak+m<l_OgN8KR0lL4gpnkjiluZjP}eKqSfd32aINZp*S$jbUa+19j-N;YZ47AOU?wBRHPjgDRquC#C0>QSZ?%A?!p#vbqW^JX~_1A;|KPLq45e$~6v*F)SpGb>r99$M2!57#zaR;;r&DZY#=H8U9=jBxxi<kz#8jeO-B(H>LE4#xO-EEh<tMPl&QLH_f!g6O!mvlPw6Oh<`S?*N+KSby=zNW)iGYv2=67fyfvWhaznVk$^7EyLp@&*jS<})p|Kk8@9;ih4?;-jL5!Ld6W0Wtn5ue2}~3inq1pH2Sz9|xLM=C7`AZdx<r96rZd;ydW<Fxn?;W$P5vi~%H=PqO%bvfDV1fRNgFc_StN1$XqQ<Gsdkp%X?P@y@zhRpQBNsCILo4bX6dWGoAzOWarxROhwL@*Kwst}=UEIGDvka5mIK|@@VNQCw9SWw7*|UZY|3J=NbQsRolf(#bzd=WVyGHh!?4(%@ej7MJEi|VEwq;ATE)aAJ~$v><BreNe5xTLkGRRSe?4S={eOi3SQh2|g=o<(&rtTBVgp#ogHVG70u^zF^1-tx7AAq6??jXV<}fEOm2M1(PR}ll-zm^t3U{|uSyh2hzdzOeoaI0);a4Ua1;$X;AuFrbSR8Wu=tJ%SxLsDFY3f5c;|)~PA9C#rsiUtwrav?Wr9~nRK6q$oG+iEb9Sm7kve!J1;;j(7RYfxkY4p1o7QE^lG&hGP@$?bcC9+P*<(vSa@a!im8cu)^$Jk@}n*?a?+}9%(&PuQ*%}1gr2{4OVxl#?Vx5u%thW7NX6E~G&^G2WPl>^7X_3s?-QXshg&$L`80b<*O?(+i&La1raH%J-Oi)5ju1n63mjdkxkVt86LLnttdr0>Tw4$PrV`od=sC_P&2>;aD96ncOzSERFg!R#6Zy0nkpT2)2LDbSsnk9XgI$56X>!rH4Ozz7-ao_!m~sG|PHS5J(cT{QV@ZJ8LuPjY$<J7EGNv&0mh6d3+M3gzSn2f7<#{}+?_NPzA-|2*WV7|0qdjg<i11o>I1J2%0B;Qan#?t22v1CVj%6&U>h$(#1UU0QR7<hcxHS?}(66)=6;jg}NkPAiGjr`^#Pk-_f-G<$P%0fHuWMPow4+@cunvi9uqpcBQ=M}UmD&X3^?UO`GpY0hzA7G3aCg#&Z2<Gz}=9GHg>V;-3TGsrD%Ka{lZ8O0ikjhJhmZwEH^W{uU%CP3_g?)}9qs@**mIMB@|P5$!!>AY#DbVh-Jsb)JQ+gO1ZSz_()6zCpE-PL<~AZ3s_BVVGxes3a+g?1^|tfV6Wf+%05^*G6aHhSavMc0hK8RsG($V`;o+<iPs+i}=vNsa*RI=aE;3dkSw>s}xllZ<hfgz`aB>5~cCC=k5wg%dWT=y%_izj^;=sN5~IJ}!N2RL~%0v?AM5guHBIJ9sga`|VnNy;`O~$erE^pL&gbKK8|}EO(o4{PSbbhDZw;=p!a_$O1MA&`osJADF~p0yOm}SHD$jmti3s`S8j{09(H<&wBPgHg#RvVM0X-Fb0W=?z(45Vck(0i&q~3_iU@|8B?rem6~&YlxJ-?iH|_mit_iHB3huk<{RU^i6ahl=e_ZyEz#&f1?r(sBMcQ#4aDVT9Et?!?(NrCrjM2YW7M5vR(s}$X*62WVpcMypus2`P+ON#Aou}m>V;5X7FA=#@M@Na*n0X<4wHvOR84^>uX)hE_sm!x>-mb4X*0%JE70*pQANpN63LDP2s-n7nzds<I4!p7!l+^+0Md)v7?aQv5}<28m&7kAaA1T?u7MX}#&irDxu$To^%1yQX5XkcoWZJAUEFs?3WS?gD#V%BlQF~$iG0l8Q6QWwwJB{Q%2pL9MNAjd3Y+v1SXHkRG@_MJ8<bF_7!dA)OR7be0AnCQ>Yrx7Jo3iB1Jh;%P|+l<5Jn#vbp)`PtF$X4+CvEtN-5S=PxI)EV?#99mrj_lkYeFHoLl&Mt+N5kU>)X0=Wv|^LDT4sUvEa`?|zwYZ225_G#@V2X!_V2cEZX-A@Kc2c?kB!!)2#h;<?=zgMt#EDi+fg2DU;F+m}>IB)||W+4p{OAnJJ1ICI7%*+p?@@{$b#CfS$IXf!5+Np?AxScWA5f{KyE!e=-zMzg$Fq(CfSoYoCSXUVn7{!HhvSt33Ji*jeME?Rv~de&pAUOfq-5uE_BXIrmQ<iH49%%0qFpoznr?bF*XgN<m@I3D^4WCA5*c(=qx09E)U;YwYO47eO(_j8*BE1va~;mZ%j^*5;0K?00%(@~U5@mbp8DA$6%KGaf93d{pbMzW+F=!REhoc{>t0W@o*9ZG2vi3<7shsdylL)0oQ^w#Go(5T)k;f#D3RCtRetmO_A2$7ox>#3(eIL8+jyK86scyO!Sn$2`K8w<C!1sqF^C@?g?&VfkKIZ;oKd>FVdlE&~{t~o={QBRKoAp%LKD2HVB87`w4LsU@@uk^K-Hw}Wg<A??0sxiaQTW}h>3umGP%swoShe(N4%_KnV3e`R-abRq^LS1rT78+7{?pf#=r;>7mqE|EcW2Ud&b=u%#2iliM&v^@ujYu}}NJs|!6*W}(A|10N93RkdZ3h$$904~KIZ)CcJ_5lHTz&-}xd{xVq|_oB8wn6Z7MHs-5A=Oq)3&$$DY^IV){@E){4<0wOmbF#1p3=aacgZ|J6qcrPzdbX_T4i#yF*~#s>(1$g(%`gQ4w~S{n+Nf7&rz}*V(>5;8;u?dB4QnK(!^NHIe|`)2p$<FPIQ=udS0)ttp|vjGbT(bWg1LGnv9pWs_q=Y-_uCz?T;kG;Fu7tNrCQ+QNdyiMpf))$#aujFzzi$-5ge-J6~`6c`b<2?fS*<?vG^ghEXf$iMcyqiefOlzP<#4$Rx}<-jpa2zovS7FP46efZ9Ss0gfuLKGO_#YOLU0lGW6bgu>r1x9!<@WmgxOaYx}AJAq0iP8WefG0qAW-c3Eplek(x4sinW{bFn(oEtY{xeRHvPD31T3M%r;+Oyf(7)G_V?fwT)yv*Y+1a(^gCi5z=7vldnUW+%cT9j;cwbiJlmNj#p;{XWFb`@Yp2Z!3t0NWX^YkQ)Kummwb5RtC0qpKYi344mWV5P5JroGdJ~p^lDL|ABXR0j;Fox5l{aE3^Eb_xIRyZ&RLXYi-W6mB4pj1<vXAEVJfXyL~q?%fR5i}8tZ<|>90kR^s#_j%!0-?xj?vBP40_1vpy_H)ZYaAGkptYU=-DuUtgjPBeT}H)%>G(cQ7pelG=>E3DSX}`spL~7Z(6~Wh<VRkMy^R^>yP=Xu@w!vl9`pepHmPWR_UqQjAYeg3@mg~Fozfe}x)!6n#sOU^AYml0%z5%Cv(zg*eZ7^^z71tJ>c`4KAVS><7JSJW>h1?fzG$yrQ<p11wnY1AS@Mu<j#2)iapqZGU{$rRPiW9AK=}(XmO9mgug1}!0B$IkEkI3-)|?b-?fu2mIV|TRa&HL`#DS++AK(P&lF~nRnB=GefmHc+NIihS=v+LV4t9zKLUO*K9bD-8#C)Kp2U6B27!`7}FhPt2h%Pi`c?U>QNhHB`*$7~<*har(Lz?dFjWEY(hDg5#QQ;i@=@`@_<%}M1CI9?}ubMGN-J;tKC8nl~bc{)XL<Oh#z{U`DEwnuDjeQ5Ic8Xv<>9(E#U7NcxLtWSa*)T%w=~WguFbg?Voxa5ImA+Ra%mGBWr5PdXNvA+a)-=|?E4$6SWPu;9iIS9gfxva=_<}}n0@K&^b;ff|Widi>KpEHyG)fJ3!+Ss_4~5u`bNh$`L3nwOn$-#fY5bbL@@TZ<z;uXhzEJmBfjMLX-an*rs`a@%#(s__Nj;DI7;KFGnvw6PC&W+}O@8VJ3i%Fhe)Bg?#qwYQ8X$y?cW(GK8sL4q^Qct<6zCe0kNZsMHvzhJ2h~cqcEEw|Ejleq5tkf@Z5F?S6J}DfFe&O0N&|7*{48Zgpdz<5b1N<`8)#Jjm3~HV%&-YyTeUYoIu|7lgv4p7bG5~RP@^+LNhb<~j?@x|yyCzd*2x~+abO-u_L}XZz%k%FG1X@ULR@L7#&@{@;jmux4S0z1rruu+q1}@g7-3t2J3c(FqbxlZyuX;mVB_s2U)ecW+5dmfn%obhthdVJY-K|hQPg{+_J9I0m$m-w#2a9UPCT{T0?7Gw)_kWIc8;F^?U@nFXQYun1?GVz+gX3*z%fYLGl6&ontpP6lu%#>MRBQVFF+)dYT<#j7#v=IV*(Z_vIH?)OYQAx4TcOgcS4My4D|4g6%%3vMf_qt)fo`#C2zL1u9O1N*PsSeh!GUMB$y){Vx3HDWmfAUDA2XocjlRJtOCKUxGlG9#7+)T=2h4(DqBl|*gajvjD`})^dWaYJY6xxjRffKhx4h{+}_~VhZ=67DYv<8=vGQh_te+Rn?xp+eMVts>1d~YB2$(qlHBU6z4`&0Ed2HRru6&fKosxwtmV*Xn0aOu47ipwwY=HlK&184`!F<mp|bK=06xUnh{V;~4<8hWvvi_P8l9yGW#;-4k;7&wGLfy;(K;JbZ2qBoG;}v(KtS^TPcQ7l(D#=EjD^labn~UC=DYog0cL@?iCG-_5Vj1~sqK5f6DKK;0%>bfhh=THReS%l{ZfAe;<D0#jrQk_QGfSyFO|a>Vz@%Q4$9UDP1%kZ&g@1GO{_vLTGBc?0Y)HD;hA0t40Mal*7Q9e0g$}7R?=0<2%z@o_O)jOz~ArP7d#^X&PeM;isqg<&?Ms?&p6PO;T0b^FvhC=%_$DdLL`{l#v!`%;@)TnP6~9_`p2H<OhsqpvY_p<7!X#zm|?eNKJOs*@{wA85TZ1y)PvE?L1+|D7uD~TfSIOnhizOGK&`z}zG8^QMtaWe{p3Ih{T8~b*2XY{W3s7_smB7!tB&t=%SARgD26JUVe;$l3FjXo;NP{5FaLQy4toybDz|Dprv5RAvD|iRFa6Uu{ZaJs+xNx6@%{a_?fFvYteWyOS<=d9^ucnC#p?s53McRX=Wl;~oTmJSyBM0)_Wi|3Z$5_kgUW&VV`k-zp?v%OMcT?6!}$4Q=abqSs8%c4AC{{LQLvWjpeCpgPtN8G2S%9BsC$4h*5XT9o;y=YS*UJ}U<Hf;3v~Qb*?Y-DX>&e?0oe<&I8)~ihU08kkNuJPE+Ga}2R~rq79j>x#kKivG=@MpEMz<nNVF@&sB5QmKm!~hMqM?Qv#`j4?o?h-k+1}q#f$pF^QUvL+%$wtfoMW@Yx5j9X0$AK`P4${=U9V*^b|^&;}})0ezvzR*wkSYyZ7-ye=rL~xqEpN4g{f|v)2471;XWew<HB#DL!+6Mdgh;jR7ez2Ctt+U=^4H;v;4EC=lnHrsx$oMy8Pg4f#o%9wsBuS1?UEd*laP1E}$-ZQv*nwSy%imZBLOW1?bn=1+^Y(F3X>rV0i>Lly*P;|_OeurkC{f!=u=j~p0bocVBz>2fF77%AA)lE-Yp*X#DTe7*tZup(!{1I(iw^uXUTGm^&u-cq?!niZSZSt=<rl7|`Dx&5vl#=iy!`}{Hw2n1NVJ-^&7&halmi5cNgst(Vn?>_b;V}F3XI~W)3_hws+vf-9o0JerG*m9#JKxO=!CZ(<`Foxq$gR>NvMP}XeMf&@K@Ycegu*rY}Fyv7qBS+(60vtoRFh+eApnIH&yTJo!0?a_t%QtvXUGetElEh^NzbFRc&EWKu)!jRu8FhVy5T5U>NE-KptgjHIfaX>y3RdB9f!_ro)^S(3tcn8NGi_()d+^MdxQ62Rs{Z1{Y-{pi<k3J|@!^${q(ZC;kYt!90?6xwWv8gSJIPC_beBw)yyTEY8=9U@HF3!M$A`GjD%&&kLIWc2=TBKqqgPXeNEPp$?+E`{vQ^?cut7oDZqch*J!hYV-0#Mt9_=tyG-nmTeb61LnPChcBJbZ_z8vlVMuz(<9x`K3MVPs29Zu_s(eDyY;Sp9@URNm)BAt@PSs~Hn2syaI6Q-fD2syZFXjeVI7(pI|+MSU}935Y3-R8?#YvG8(bM7YzoxZj%?;!J-2&J59&yUJA9gSRI=TNF7+fR$_x$$=ORy8u0R`{c#T{mi&l{ed4MUnGq%~sk|OWr@s=F53iT%{1S+B$1(j<;ra(pDTQogb}qq#GVz9JVQi3?u7rl3<NOKP&r*uuGx%ZTjvM=#I(qW%u)(17nyq@1KT{`2_Vt73k9VYR3{=r)d_&=25S@>KUOi)H`^cq(I=M)L+zcra+YQ?ljgo5cszDw7@JvwNp{fr}Zrgj8F%kakwH>M(q|RWPUs+0*IsP`N=ZGkr77~?)eL?{>41qb~#nfGs0Z095Y&ZNcKl)NRhNUEW#A5+|abrCNiA$yN1+c^gfn37D!tKJ>Dn~vaknKKO-^>_2RGA%_j$fjeJf`lL*P^YSFRyVT5FKDf02GCm^G%fX&_>pZW-Hwyv-UQl>t#h2J;yXaw;Ry^UTc{R;rB5xK&;Q+FKbzO}HLZl^iWOzLit1A!Y!4<|^xs@d1?%4Ubv{k!5DEo`L?EAqtOCaDHxWD>8X#a3mGy>D!Gl;@~GMU<lz&vk=r^5u8WVG3a|wOjU@9O#bx;!mwgqre<2e*JI?bfX$`hwTH;$BbbM=xch2K)9>@^i!=W4;DD<>pR+#jjj=F+$MvRwniW|tv&2&?`(~rhKi^=HRx!ehRW@F>wJO(L%5@;Qfp*V(-Idy-Q_?iTYT`$D5j<#k2%UM@m;!Z&(3mS9$RMdI|1|3wfD|qg#wWzTh?kmcHTm;Z~Id@ht*n&*A(EE7uq;!Kb8QY1o)aCwk8U`^Q_7b6d0imT|MAH(2KefgNFm%Ex-PzCOHM>;B08kpHhD`>u$Q84UNqX<4|TZrusTfZ$=*hzd(pTgdvasT@&SaMQ;iUbnW-WdsYXkzzlR*-De_xStCu}uKsMD-f&=uO}7b;D{Dl_d)tf3<DkG8)4Lz<9GEr2S|tw5fv^@6smmHs^4`>;N{BNc+=**@(zntqz61yq(@QSJl7&Sf#YY+#OIb+)_G+DH48{ZqRFIkq)KZ|klE!JH3I(EOlynHM@DBqgbg%b%l=fjEw&A^QH!j(0pirTTP1ZON0*|v_jWrI8A^*>a0t$q)?|zvjd=g*;jq-XYiyW9mwLpr>VF;C?paTxg_a#8reyJa51cd?NdYU=qD9CX9{O-<c)`hz>R$tQ!__Ib{y>oHS+6!cj!g_n}(zE5!cX_?`9LAB=cwRhUBY+x;4^7X=qlV&JlcQYw=JZ_)H7GEPDG?&_m;m$GoSvvZCqUOz-1^NrDku<gCod1G&rE?CBooZ>LCj;#+;@*_1B77dZ(e_&MM-;^=oD`%o3T~5k8Pr)n>CX5%J<;sCYn}qwH4{=h^?CP!a4^+d}!9Q-q4$BPBHbG1ek>e8D3xx19Bv;oB&OZ_>I3KI6eng`lrdf$1v{;i@ohfKJRX%rSUw1iH35NqIt)y8kD1ypFX1Vj;>VWS?v`v0?6`hP=T}r=w4Kxw2yHDbVp$Mu}kvc2{4BWF#M<?DSwK>K$GuF;AXk0dVx?KIK`5=2@vZx8Cg7Qn;cv(>$K2ilmn&4G;u?H1Uq7sJl09h$kX;Fso{xIow7M9b@pL7RPvqYC``er_!R}Zi*3HdQCXB?diT7YyV5q!JZDx8@2VLVPEUX?ZE0hNDcva$BsM-O->hge<1WSEe0mV48#d!ea6YGX4++qnpUa=Dnk{P@5VY!5r5BSA10J$=uy4L`Ak?1idVxshXWZ2Un1hgJcWQzI^X}k3aMTzaSgk|4D)V4>ycU&pLV>u=+mH7Y2*KI2eNCXy^I!}Q{=VSlu+=eU&I6BIGluDolHP9QeSs&W<$?UjMh(-Og2XpCFam88&(=h4(EV;_cb)^YSe-k2#erB8!U`4=;FxJ#%ij@7J;Z{gt+BG$X<}nqudCtHX*x}8Omm|z1In%X(}YWx00XQTr*2jTngQ#d_Wfc6Nd!Kf*t;Up(<yPF>t`J7e;a)!o)&;P(Vdta9#0EUDx;Prh@A~aWOih&s@v<NvS02!SiBkaqNTu?6tglQ#NMRhQEG!25LQd=wX<XSL|G%&rrVFibF)UQO>QODmqdX%GX5H%w6usU>a}f`S`R;U<Wr^#=lGw`*}q`~iu&r7!~Osk0QZG?$v}r@pt-Jd7NTNu-t^X<(_RB(75#_EYY=TL{=Se2)f=8jf@F<|melyN63DC((NZq$LyeCB%8I8c^JR@@l|*ak`52)0+^e5=E^a9>Krun;a0cjR>z`()nUTQKLyDPKMgmJi7cAUoB(PfVhgzm7Gm4Z}GsM`@cTjIVY>3fOohf;S7*(Z2mSFyry*~P%OQ)Ktq(BHzTy@U&j83fi$Q%q#dvP=EBT=hlecSVqP*N$^jmiU^Y{=2=CuSzkK}qF`Hd>;<5aU6lcs>C}*vn(7#(|jR|Mud|$mQ{rm?@==9ClcHoNhg=vXR4nXb+STo&epsC_H&S3`zBmGprmp0lFhlpYkj?a7TK3JDyW5Z~AX&mpyvDxUuiz>Ocf%*qDM5uZxVY#xdKu_Gq2GFB<Wh``PEf5dU;}ONyCvlMY+oSX(GE@WpuzRISY_^Q$;N{OP<YRNlI@F*yag+i2swQ!LYQ2Wz`Nof`WO(Arju?12PR0<^Z3x68tp0b1Lg#aoWT&@O8vlK?Rg%P%K1wG$Q80tcFS3Pl;WiR$qS6iJK&CB$LFj@Gr>x4UfEGq&#rH8L|9R7sg(HERhl#4KQanFAv{mLG38&>i{r2aW<owHH2`_!+4Qg&>2R;A@`15@3Mc(b=0K6_`jcCn)g!H<;#n0*tWV0!5iNX{(-}%R=gkqg<1q`N2_c<mmNO^|RTu1Xvy3I(5s5hLuU^<5+!~{D3{~0yy6XK>O}k%q7Fh&5OVmi>uxd1xDDLmjyrqQ^2)aZm)lGAk+m`B@#UBTEOZpvDlL`)jJi4xhZJ@`S)+MS67vZJk&09BYA4#iRCtGaf?0<Ugh%a*GHAiTKL1v8WU|!fRJHYQ<fYBLd(?y<={~uRPbE09*7Ch&G{}?yuaw~u;a292-=TJ-wVbBZ9?eRCq<LPgEk={L8Uk@Aqm<ro@&+z$tA#R4vYZE`l=_u7~@6dEe>=&vbO`@pEiQaDiGAyLaQDO*+roV&Ac6a-*GrCaC1Dp=zyh+a)4~$WqRF&h9D%~1>;hMruansNICpR`c$}vzUr&3xvTVt+*vJeD#LbIb!hUCJHySNS{syp3ZdY=q)E$vaSCbAD%S?uy42Ym{<Z;jx;iVcUX2Mbgx72DEODSaXtTRQTIU}eqQ33IUwtrY8!wlcWO3H2Y}7UxO*d;)Hq^hauW?|6ssIbr88Y7-<0SvxH>13I@s8R*A<}4NaA^L_h)Jk)st*`px6UUIFvedT<Oj@XxM$pcRk9O*Ga6Zxv8uH13+$CpAYtj6@u0ItAVF;bJ{rIg7mhM3ILI1xgs-=vXDcE{Twd^Wmk(PGH4hJ0{$|)fsJH(EY~x^TYHxxO;S-=cY!@{z5H?Q33v`ds%3Qa0&VgCf>8v-pi+6nF^0581fb-9`{fi+)A&BqlQ#Ohi2y4E4HBMEWhGL<o;IG!>CIx~iDLs8y{>3O!=pF0>VobI5Ko@F0&S8s(15pS*?;a%v{>6H0Wn04j#JoePH}sB%)evN{gnaEem8EPdq?OA@N~sf|aV$@lIMB3SoH?aHli{H;6jO8EeXP?Nicq^&;-4C*CowKe|A=oSDf|@W%&e&z)|r(*ARQpc=V2$2$-~xkl>*_)dV5eMS+YAZ7bVmS>8YLa%2>rYd!^<tc@1D|YYOzXuG|iWwIY@*>}HBH^_Kmdq(I;n?yV}z{^5wvp8KOpvN}i`2P|onCs<@S!u*^rbW-G!HN}i-`m(E#6f-tysLU2Keq4X^0n7+M8HVs>f2EB8Wc;+7jOZ1eKC(fG(GkD)?9JF(<$vOv@X|39)^s+fMUJAi+?1PPl=BUh$D|_ozMvftKbD7odTbn8Il394D@KP_#z<uTmDN_9=kN%tg<dB(5HwmJJ10r+T8afdIXRhbDHB4mrb)TjAdDoh*fAi2QLjG6gV`BqvKUe5O)?fDc(_>6kxQ8utdZ$A5s<P=@>Zrp+&}&dg(EGXb9~osTyboSwt_U+J#R8*1&YuuFRLi<#?Q1*h4V*}jvD7BFM~vasaq!Jn*iOdSK5{_>5b3vIdV@HF|KZ>(_R?~_V07_$c#--D=D{>n#aA<KPfDqe;wobp?_n!NxvXK2?ITrM-CmwMx3($1IBWUQJk{3U1jaE6$l35%6qHQY@LvEGDe43)~zV3wKs1$)}5@g8Jfn8O&gzORg};XCv~0)JP*xdTl=eQj?B=ze`aA<|G?3@>cS+x!DtfzUX}ceM%u}^=5PW&Rm(&UhNTk<2jBI+N#pG?I$`bCt8YH0`CwB%EUmaEuiIz)fAhh4?2x^t<3=Pa6$@6!$Bk#s(F>`SI&%dMjG$|{w2kLLFeb!L`^AB-13p#ij;DnC^r0LiIg}effq4LSjy5=O4Av1Z#m-{&f09}6&M&1^W9x%IGW=08b-+20Y3_cUQy?7JuUAZ0BmqJYV23G{BtSH(XtXQF3{rc(O4IH!CXVDP{A!GIU>-)Ovv%HITIN`{*yP~WL+c0GQnk87!f1X~MqVG1-IM$`BW*v-I_Vr%n))?%YA~PFpYPtzGx-`!DJgb&Ru5^4g)+i&yHMj_?w%E!<NBtl3pIoy_rY`I3&E)CY%cY7m|20kf&$bdivrzH%>12RK=(Tw3og)y3LH?N8)jHs)XhYJu9dv>%vW>>vT4d+tZedy8bZsR*8PJ@=f7=oteeYz|Ikh`3<!(*<xzyOInbTUqjjCj{;lzLulyu2ScYEI(4bt7P^o-RUqs0I?LS8r5r!)IK=LVp5&72+m=x$n5_WGWb5ns4io-mebD*1_z25Y!UtmCd)fc@VlS2mLE8oP?4=`r+ZUzHu_^B2ButxU{N!lpTH3ZHU#ZBZumta<1&`_-85;i#;yubbn*kOq<2QOJH(S8ykp4xhE{pjoc)@u|*c!bI;(ajqnZR_Pqi^nJsZ$cVlQ6Tn<(QBOo-7JFiA{UpFTI_<&gN%%>x#B!uBmwMl{r1#N8sR4GKSw6e<dw_ZaESsF>}X4wI|G7Cdc4=(pks!cw6x6{?j=C?m_ONIz1R|97ET;h3zW_DRMD`}Kdo^(*5<07UsV=;`f!KVdgwn&#s_K@^bKW)k+wbw7Isa!OBBWvAnM-IbfN+y^zG$}p)OE_t=ok`;sa)_Ybk<dbd<+jExPYmUZ?WdZR*|Gsb36oALV*$c6HdekAc;uMRW3o*UV8I`#~K=xh*NyJuWLv^_6FnT}t5*_EMBy#;=DQ>-y_LSfMAe0HKL>LCLzs2ae65;MBbb=$<`Gx4Jzf-8x_5@G<BtsW&qNx;)_S<dFz<_}(Ft!P9s9fCI7aMt*b<<NuHU`5*ruf2Pq6'
CANONICAL_HEFEI27='c-nPcOU`D;ZQY8Yv0>DU^~eG;OOUydfgm*;0kT@?v;!E1CLU#&O=J(*kbx{C=iEyc&krl@iG2Chn?)YJ>i^3(U;q5`r*Hn@H{bl@r*FUh>C2~Ye*2qme*W_L=TBe0{_yGFLHNrz-+uqy=kNKOK1wYGKltg}KR#{#_Fw<`zkmJjzx~f&+3LGbKYji51)qOk>-t^Wy^QwT-}L&sJ!?Jx>c9B%`G@c0H+_~d*7KV+o1O9e=-+<$@%t~Ie){J>{Sm)A`10eY|M>JHhx_h_uYcx9-+uSy^Pj#xv->?JR5&Nh4gc7|&)=f;*T0)N{{8X`$bb0s`H!Eze);qBgIN4O{prWAKm5z*AOHM^&p$nD`TY6I_dopftq+2K&zi<6HlF!fvB~Ma->vlC{rf0g2(4RlLOF9PVcJ6&XD{t(p6=i0?(GsrAL}@wu9Jkm+6+P&mP54NcD;m_W7J}6L|3i!ODGkm;DmNs4MN>xoE3!K>=Nc2{f;qf63o_e!k&BH=~fK6w-b8L&+GV<Ht5+8<{dv@t&E&fN4M|Jj=7GFB!G{62j?jJTteHk_>^pR`93UGZEfYLf@#b0p2pM`6)W<dMmuLF;qv_Gd&sK6rRIn9F#RQz14eQ}8!~ulJ$AO0nae0x-SRQY-a`nrcR!@ktKGp1*1g_6?5E+7lTgpQa7^~p{JvJH@51}yHBJIfXE*^%&+iSZeZS9L^!thtCYm1U2y1de!TBX&&hsw2+gwu?QKsLdZvCwJD~qrKhL`W%x4aKKT^3<|_z+lkT}kLOy6QGeTHx?}dCg{%77!}lqSd7hu-x~1ty`Ce1^UiHl%C7~y!G>4UOV$_Axzv>C)Bof5;{)*CF~=-Rv=nh5Fi_}tFcQ7f@zCkxO7fv$<FwW<9NTXb8=|hIE(MNpfbYj<{holTaM7ra29O1lzB*f*5=EG^e8z58vAi$$7KyXvFhJ#n#`%;1e}12baYPRJtNE%7gx4p#XdnhSd|St)t3kEl-U|)c$@$xG&#NMe1H~5E>i6-5AYpVM0n7S??)d)Cbjl)`49OGkuQW{LBR5)#i_?9)#}VS9cMIL4;dMPsQM8>yjk5Ma6$w_03S;cTspYf3D)y=W67nyBU2&ml>{g*AACXD9g%j!cediH$ru$!@tz(u2LzcA;w-9l5foq>4D%Ak7V(dbj)g-uHxa>S`B^}BK>P?{6dxOBQIpW>arUq1X-SJ!w~x`rNUo(~=+Oc{%I`ZaF@9n)b}PZPwPF@W$1Xlw2==`8Sof~xgetO@%W%Dbqpzjv-a4<9ZNlehVSY?ygLRSsPH@ozRj^Y+QldK6fUv|irkbv{%n4X{F3|YDXdzn&F*^M-ZeO1Fq_}j#R4$z8)#tP!WOChr1v6HGJC@(AH}44mtLN%)lYDE@6ILWBr`@sl%)5sv4ZoCFM3eoX@_vsGB4Fj54y2+_7D{X=!fK8|3O1l7io<trU^uR9Pyr;ofq`ig-PP^*5olspL4DXx?`hPMLLTyTxKb}2!dY5ipZzSb9VRUnxYG#`$d&{sD<?Ea!kSo=GW;cgxe_tqM=Q=77a*k$5w$DhQo;0H0dn`l0E;9$H|VNhgaR~~v%;bta9)0QaATya)wk7`u$L_%to~eA62?kSfO>rNA-`ig^ZThUBRma;tnb9n%@RjJ#qUQzaz?}!NtnIH;_&Yz0UWu5uo5SBNQXy2va2Ik66{!4ja9dlwZH&t`*!Tp@{j-$_uY+|iV`N$=)O3}o<uVpu(UQOv?kx7Ct|}fjk~WvZuY3$XNaA)3b+6a7W*gW0%Z1zvs+abG0)xb34=)*>{mXLPz4U+N08z#!A?m|gYsDBI|v1zfVyMA;m2p?$amOJetJ061dtut%~}vr?Ln)I={pPAvy@Pq^V!68lb!&>e6j$HsTY7PR`ZRTiD@CXmibf{A;={_LCqlGrezDLu<AoY5Tzc$QSVqCK<Ucw^M&ls$agcK7j4E8)=8DeTX13k-0hswAjFI*l~lyo>=wJR8-(2@08Z2u+#xs=z^B9s!BFXzgwsZJwNI)~m}}!+m(tQw89dWqa+sF)`-uU-HRtXIjP@1k3lK4drUAjZm04i#kDSs0ns5SeR04UJ^UzN&G;PZw4lP0_9AQjcuRzm;!!7q?cWi<aYzrH}G<TZ^h`TOnVW||(kX4780!p5;I_TlhF5rSYfYpn-AdYGm!kD2{fva-}>VHQ#fF45$u!MqOE2XAE*cacZS(l8_Ms<@Pif|;)TD!ggK&X~rkmh`7^o?$%1voO$1n}|FG28|$xZFb)ID5OetE4H*E!jbsmckBlXnR-CY?c57EAI{`0Q%&>;fA=F7NB;@mf)H=1PA6z+y%n!PUu9=mjF#-J~*^}s!xLG0J}i9x$w~f>khfa22APp7T|P~3xJ&}(SR#T0?yw@hEqY74SC>JX0;*E&anR{z&~2Z7;bF=R$Izn*bOB>Gn`CE*U-%;3!g{&E$q<>VcTroCdiL4lYo$f53GefUI_AXj1sE5!7GqGVSuo3t6H*{?Q%YE_<m${^OPV!c*#aVgt(2{02OkKS+6w-X3Qag#oc;>NGrnsz`)L%5DY8bYViLJci5mGxQCJe4CZ4mSbjM+v|+3d2tTndl<W)>e!&BC83FRZu`#}{+*&%L+=&FZ-E$ceNAITuV^UiH@P$DR12RXzzPS)?&@stsfYu=(q3K0W&W6h#EnrdHRZOVE87)K@!Rr@N8xS~;V$$#Do*x)!d3cmdZm0JK6DC&&p75L3>08Yf7A{n}*JTJCx0`1j*Cjy_JVLXEkL=Vc1UPfUtJYH|O<W)6*^X^ZxH&0S+^Gf)k!}dc2&~FohPdCkfs{VsON4&URUG=a-TMfcn1jPJ;Qon0>nXSV06DlLlZLYroN)$aSB?!(<XUOKE|Q(1$IP9?kb>zXhTsd2Xy-KYJ8S}<EYxpGc{uu}a~gbNVnZx?a7TERTYiQ|)WQorQ*_ZNbq^rj(?tlB2SF$)X`$#&iLMAoE&*~jhwkZJTIj$9<N&iI`dM~eIWVtg0tXy^buA6;z4F>GVCWVtU}{(r#*Wzn7mfVB$92Esrsvq~HztLh${|)SCw63~6|vA&xaA>ZOnM5RGVEJ1x*<Jk>>y-Pf*i=V&{df9OoahJyMs5OF4L+4GtYLz4kw`ohPZC|m3A9EFSA56;>?^Y*3(?+4fyGj1K~YC5o>{*ZTTIdFXk%h1xsEr(U!MsQ{%O}w6tm{yMtl(7S|*GduPaIv}^${Sn%2DD<e!B(AeQ7K#9Z;&~LvHrjt+t7FeAT+^T{NAPV3@y5TU(?_i>60G!p6u=a_#S{KhWEZVaoum)RwB?0UaUA3Mj65wBmeh5t{noEEuHh0SMenHuuh^%e63UZ7A$P#C_Bo>E$EtnsIIaw1d5&9Ne*wVfQ(kih&x~KE|$haY7n2gX|d>CUT*%5B=h;>8fWlwfp?||GQH8H{I8)Ed|3Zc2@1<GN|>5b4XMj<BKQN#0Sh$6}9!CH+VC*qeW$gzQL3K=62RYtC^BZ15kzX5QUm})-~HbF<tF$VD0N+%!P$+1rmlL;A4Z*fx%ZpVZ~Py=zZjdpo18=K&A2)ec<@`3+(`-LI!Y(jwR;6w{cNCe2x9N=T~cY*`P6N7*QA97=WK7!B$kD*0#l@7ePlprm@n_FfTo_`3dsh_KF;WROY4xO03yh-n7?o_QcI)b>DEgS(iO{0B`4387v#a=ydgn3Yp4j{RDy@xU+LR`X97GWO3R^flZ8lNm=^oJp~`zlEoGO5#Mv=|bL0KpuWJet1B5GyV#?8-FgXs5Sm0eK}Yz)H?j@BkiJAJFu>=?wa&z5pRGFb?~eEF7VQw=4MYRT4sPx%zzIuy8u=t9OM9Dhv%jm5XiQG%+JE^Xhv=pj`F7?h^#4F(E939h|UsssOmNRy2Sf%CTV;STsO<T^f|-{%kB`3G?78IhF^C9kPc2Ms7AD;wj>2o-pA7Giu^W2;mkzLEI%iICRB(Pq<~GGa%*sV1c8A(Pv;?sQUk>BW$e*7g&KYCs0(@B3>RXwp>=GQ}}T+R+tS2U3yLcgcHueg>ARRGC5U?Er%BCA|nBw%n9%f%BjNf8C_8b2uoELI=J7GVgR;n?)ZmSQoPW(W4%NR_-y6+!Kn6ikm*HCLB)9sh<Z_#wMR${*RTvFz@B;uP#-3ujqz(IOfk8TX)+yT(Oar5;6xuz*j+#Zjs1643!5N(TNx^P3G|OhR~EcLo4ScywSa^$i+j@+5pP+P^+(5W=nUtg3Ld!f-E>5dqKMi6!Gk0~@Z&>Q%_DeVRmoI3Pn6LKa1vz;gl1iBz-Kmubqgi%O8~O(qJgk1?+Tl>v_)(#t$5X!!>z6b7m*ABJ>xtL_gz)BXv38jQx`-iAk)LO-=={hEo$UZ&`c0)fuH#SLQ9!~RbMu2iK41{2Nt2bUzW}2_HhCLm@aR-GJ~QydO57PzT5=B3PqefX-svwfAG(|8wDrcFwrOUD0@y_my|AC<>lT<sH`neWDpj;1O$6T%fUbHH+FA^<OKdL*Czn}g185=aeNg(C9+fSZ2OJ_1Z`0>P;u|_4&sMJz%AT1<^-IINJC~kyaXt}BYaMg`w|+qUoZ+3RdYfWHw^gPu?r+nufpb~_(mN@^U{{VDX;rI<rEZREDtFFE&UpsPRp1RqB2L!CF?<eg{}rxT`|Vqxgq%P;7#&Gt{YZIS$DQOVbJD<yR(vzCXtN$1c-c+r@$8BO`<16W(5%+r-5XpG#ntuPpktPI6e293=%D9-%5+=K0**?-b##NJ6gbEmvz8U^jVR&#jZUO<%Py;rqgxdd6?WM4G>MZ4R(_T#QEL=4t<#vk{x}vL$w2kI6*+DaOuKtSGWzbRsGyqA<!VR>R~g%=qW`958(*|tqd81YR(D3pV`7f;-NtbRa$hef9Tqjb4A3#wIV`*mcfM0aITMl9Y_-rzSQn+5`rsnlVE}_h7VKWgi!ByaEJ`yat%K}IsmMpAPn(nBHB0Hn~FR2VM?%mR}jR52WVSP3{A5t3BwWCVIpasM0dLZ7rmsG#?O!I+=I;)&V)FK`?AT4>FPN#Bm74ORDp&<5;5K>t|Uy92h<QLY~r<tuWLQdI1u136(11%!;h6n0xW8olf4Ef2#xt&NkDpK5SDnzK^Vikf`_|{UuwKUsy#V)MFwAQ;DZDt7&bYh9<v%%#TrdnbHW(P<Ks<sAwgrzloR9qj<A}{cD+%`_GH?nha6&Xn=j9(8B%cC>vRSIX@w#Un8xTsPhu(Ye!XTe3D}P%lIZv;K`+W}ne;I_0jz)I29NENqB}^$BfPObHW*MehV9}*oW8XuSZ%%vIy6LP+nbp{!ulYZp|Wcbx{kfx1myMvBeg5|a;6hLN~rP%T}T)b8r!s^j}w>>nFRX%onY!sh2!Z&3nYrk!rL2$B|!pzn@P6sfkW|#m52tf5F`QHxrNu>+}*}Rzb?Fn@wT@hq8ITGiR=r93D<-Z+KZhVBc5XY?By5ZiED~3roZha0KoL4IxI$@Z(p_+uGaVXm=Y(>UnIK}a{{9va^S}=A50g?fB<22UpG)zHPt-P6=Ouw0;w$T@}PH=MR0>!b3#>yM!4JWF}xN-X2n>+bOMZ=F4DRAF%f(n5j(s1g>7`JiP(k(`JOnFRWsnUnX2i7!>Ex30<8NLXWE&GT!p~)u6hxGz&yhfLo_*XfKb~psq}Nvk-y?QB#nd(;O6Rgd1*KU<dzew=n@@U^m4{z5eTRfvzX1h0vg>C6`60s7YWP+Ndo*mz6@CTi8W}1xddzU1xTod{<oJfm~bsopW!Ucn7yonp@(RJ{Eh62&Iccyho1zj)+JJ-Pbg>A&YN~c0y>p=SL?x5P)x}Rl(#z;xW%Wmxa+Z3Oe9M}EA7|57f;XR5MAmRn35SM4iCP>Vgbx&5RN1iL58@-Vj+%1P<MG<*$<&f$dwUI3xedKA+-AD5R#y=4iM_`O9RE5?Do2noKVEGLw{C_?~>}t6eshZpn!4&s5KWBES^cM$fUy^a{|K45wM2Y?|vK&$?v#*R>Uj<vy5(WdM5#uoppO+s(F3~dN`MDyW|fbO=Je6OY{IfR%=0+Q<55Hi3<)bk(Z2h0=>oUOE$;S`nVEdFUi0F<Aub-#B;K6h4c_?h>;1Q*BakVvSi?P2zke34oSnQ%g+=FS<;D^q2L6dfg)K$%vyB964w;?Z_SX~U6MQ)tn2aJh9-mc8e?N?GuLgc7H3zdwxIjpzi+A8f&!i)&T*T!<llj^LO7q~W$N|VKxk<h8%id`omNf_=J-VehT$?F(fYWzK92~VwiY+IiFm~SdGlc(R@PiM!0ix^)~fbocRS#jODH_Z**k8kWMS6r_zsZ;(Zw)^R<IM6oc=8ss)4CNkgV@PsS;Nnwq_2^@Tl)NphI@Wuvi=gw2kB%!}k)i0){t9C0%bW9|%XUFnHE~kESULm<8-?1GbcGEU1px^GpJqM6x`{y5od%K4hg%N4%YRs6se?Q5gr3)KFkLR~Gz_1cXRVv+3WLz=pxn6d$_NiciAoeyGT*>8V}dq7AeLBq^8^KsH1j+>}FjnSmE4Fpeo1t|Oo`ywL(i;k#eX%n)2A>y}x;u8=fc_=la#K@cs81qNX1^sXeKGP&X<P-70^sa}JC+)H6L8WBzaV{5W;uxDpJL8fanm(q84vz#vTmXEnL(I2;B=1hYSU9sj%61go-7A8@OHF#^y`LHu;n(5a_r3@y4u_QfJ2TYhnZA(+g9R+aS>5QOKaVw)U79x{fJ@yt}fi24`uUD}>8P_QYF~i~b4%Vg=C2;C)XM?FE0~Lhs;1VrQ!T=JSd2ruKkujFJ)B&%~E~gPT-(XsD&i3?x0jys=dcn8vISU|_6X3V-W#C@v-QRaobb<*}F%kMDz{1%gT#6%#C+{u4lMVel^Gb4cxbJp5l1%^2*n$rYxY{HQzwDS(7bCbcXnTBlTM9e@4#O)jJ`|H7L83T!LfzPwN(OZ11gt{_r)w?<CWxssmgVc<`DItoOD;ZHOD0<db{WwX(@wLrqj$f_gC&Vgib2MR6R%>kBNK7QCPH7ODbt7~VsMsuB%yS-KfqKwqZ!RJ6`t=aZxiwHi6N>O`Rxt0JzLw;p9K5i1h1jWI`217;2VE`2<u3#(A;r+a85``5ES~n1k1QJl=cj+1<;Xtb_-R;%sDCisl7)>TQVzwxJnOhZUTUqx$8Fm6YZ!{GCv%&Gsj-at>}jHNfF_iwCHXl;)ujG)tK7-cEt?wB^6z@xhanU#Kvf>8uk{A)m}+JICeXMIdW2FR$PV{Svc$TSfA8?mEdI@B=jy-bWCiC29j67iq9THOi78X1TrxMZr|1lzUZi>cL9!(>70Y#FR4PrQJna`O-cvN%_L)CclK}1TxwHIZ|SHkM-NbRQofC7z&Ji9Al?+Um5L%ZmNhq00J;3;S<|NzVEl%Gh*Txh*9A_AeS$ud7ZRXYW=wZTCOOV=uKT@cjcn{|<JskR`2B+bgeGOGWv*EF(i&M<53wN>GF3`_$8CXmcc~gKB{p4I5bnJ2ZqwG0(tpBPUj{^<ydglBXfVQu8gT?c=ec7@(L8fDW2e@K(q|hdPNUbf?+dexYFs68gBAw8<MNql#XhT~olqrU&TKQ6IxzgD0F%!MIIbQaD)L~GhIfyqS@K9>!mew8qlGO{ts_Js%i3fewT8lip_Td=zUvxVhI#q&T)?_g6+uaTE`Z@nCk)B9Cc&ZwY|N%_73>h7%(0Ls2|`vd^++Bb0ICSRi=Kwm&4(VN$H}D7z68=4l4)32rChHLO|z)brxscl0eT^<8HkNGy-ADXB63g~$(sk*HJ9j&jA)DQ{0Z=FM;|vZzsal<9{R#Sbw>rDpEc=<nB57;$dIQ8VDzjY6kP`{vlA)<xblEP3<0?)k6FMZ8G$b$cjW;E=!}a<MYB^KyJBK`y)ZPfZ4j#1ckmML8e<@anO!lg=wlSRtS+IP2t&}El#9s($N<oFNrT<OHh~{Th5)DUumX;R#tR><2%DuP-axO@;UeQ*a^O%`b}bMI&@th-1cA{neNw`AiiMi;J_@}R*EEsLNIt*QqAOg`p)3-n;_8yN%T>70V<xN)j+6->!<M9TeIPUe?}hKeIDw_V!c>7Pprj;`9tU<D6h67p%4^O#G^%B%upuJ|5T5e*Mh|$|>DG~*f@3%gcliC}`knA4V6sc!-YBm9_y&udH+1_9*Fcv_99+@X!Ua$z>$EUr(tpLvP*{oM%!Xy_4M(z+A2`vv-0*Q6FaqnhJ#?$wWd@ZcHGV8C2){7joe*w=&nyT-0?yik0cU;kq(_U*Oeql-GaRJ2Gjjcan_D=Erl54}ZUncGXCf7p*sB>qA&S@(^)&=8U-%J0#UN+&gaGLg1=O9PF@!ubz_)UOuuLJuYBy*?bfyYuJK|});#J3};rNCy6SW9)VO=-9a4z%gBRnB5mB1Vv;VSQvmkFj?^@e5ilBH_m^9Xe-r$?-zX+0!!7<aVjiY#y&V{cm%cm_#zZddehiy)p6`T?WM!!&Ty-4;#i$e%YA?7F_?VwQQ`s*uB?#EWNHK3-#SNkZU`>t_as>KJoI2ofhNn#Q{8cjTB$E=Fk)SEGYMb{(ErkFajdFevRUR%EzzDNf)UDIOJ_Ow>w3SZh@)a;beB<l*KNIaL(0tRR5reQlG~;HxL$e%|}`U$6bm@37?K=k=z+lE4=<qMw^22f_*mI@J1>5mrnT=ERZDCl;KKez1FB{rEnvv+N<v2tl)6FTY#lM<9586P3B(5*`Fd%rb<q%%xCe)vYMv8nUq}1TS7S@qU)y*Alpy)z3!`%_7WPnNgv~91)_zjm%>Md>lb&lFR|FsF6vsw*=pqXXob$E?@1}3G~khPtFqr9HIg&8<9x@EiQx|SdE2yA{vK<J%*-B->!lrxd}0<4Ph|2LV6&hDkSp@4=b(8Cc?KDxit)oh(banFbGVwSA`TSucormD_ohkw2E$S81gKP7Jb{UnO$fJ4!L&QQ%z|oiFTp?Vn#02&0Qn2QII<UZik(O$R9%nQAo_^^K?y7o;M7oqtLcs$g6ao3t;ZJWav)#9KPQb1c=6*6GYFiWMz?1<7VI#Z%M;Lh-4K$j8U`2eBTdw#=duEvT9;`+yFh<G9k=6sd>X`B&^6pcwXYk9iji$TR?f96j4w|!M4!bH5ZN$gljf*b>A46PoYdCI`K8G?5d4+8AngAMFIwvXCkHe^hTT#1FSMa)Cb`tZyh)1w4y!^Nq9r#Agrdy?`1vL{a!{qH^p~Q?g&s<#~<$GGblL%v_|oVi6G#vu@1sI@lM*|>rpKUEuIVG8!YvTa<X7#pw4q&1tZ};ngMof;~vuHvxL412Gp}FFy~DI<->=UFd{em@T$)IUT?}Jt7WsNPJQEPv6)T^LStoz6IfH11dBpK<^xwDlofjjAet<N$WXkSc%E0Ll2GDljKjEi5{kuBl_XeBm$KrvxOp-Yxj3ctUmJt&nHHJQS#J*lChG+zOy4|~gjzzl03NOEYBF-;dFe29a&RWIMJ77{V~zox5e=Ym?lPEI<5d<2wB2k%5=M($`B|kSm~vi7wOOKZS!A`SGzH|C$+tkKQCqoLS1g1P4>&;cjroD#byR$lDJ9-hGvkT<bf{$uKu6DT-_JvaN#KK|UTt70*U(_a*uX_qRxxJO2w28FNr(z|Y?uw%k8YmT%$=P1eMNl^I@&WAfq0Y6+aSdnqg7r94TwEXE&}o{&VqFZIYwjlXq0Q1ECT-9Xuw1<-C56@-i&%C0m#M6Jpl|$E}IokQA+`9KJOUZMa7Fy`83j6NoW?YDYtU7h(SP@CcfvhH2jVyCVgzc@)T@yM*$w3I>~6Pri&>-gB}^VM&anDKFf~ISS1MXR30J3bD~dBFSooDTR~v{wro@h7R1fl$x-)R<xPiT-bl*%AXH_4<^czxOgW@-rdRPUK2#<5qQ*N!V6@ZQuUweLN;3Jry*duUrwh}<m*5P-S93+;)cfoL_P%%Nim1X%rC=g`xJf69u1=H7N~!O~Rlx1SYduPi7i|r>F^nBXHP(_L;CC5OrZsMD2?;gc<pAPYGD4ICv!1%^2=Q1HrdASs;ZE+`0)AMLrwp{+u1?BLT-`e~GY>@qN1-rqb05+IlFVBG^2qX-D(_=FxiKQMdlb5LW{K;p>=p$s75@mOt|%kCUifDWuXlzxmJ2{%N)!v$4}x>LmBHFZobeXI@@veZM-g9>FGqQqBrch@XkJXjNWCaAIM}_~lfnF)EKCV6%VQ+LWKug&IP$BOFgkx1En1aJHfy}Mg~;Emx*>L=^!BKJ1H-sno79=IwKaxd)peH!)AyE-Pl$B38ElIk*hO}#j3}{%uj<2WqpWh$1-W#qqEHy>bjiYJJk|45Rm!GA={SMGd6O0`N~%kf4Vg^L^vdx0VGEfE=C$NUfIIzl4qNQe4RRW{>YjBHa(?)~L8!e50)p*Yqq1LlXN{;CBD177f+o(27DaU;G-5n~u=I*=*6YNB22+FxAY!~*fSg<bE-be8*$!6kB>~R_-KQK@cD4CXLcA8CvJenC7#AVvv@<sSgI=e9>uw)3df(#bOG^pEv9CMcipb|aNq}IBr!Y<x@XRdIAZ$y$gu1gDuS+m^dxS90ypLxrX)(r#S2fDX^JYNg5~|D=x_QP!A6fZCsBiH`MysM+`B<RyKi_OieZ_}r;?))S*2Tnm*d>-XSB{OV)b5KOQ}&h@BesxfM`A{`cx3^m$jmX$m3YSIu(AbJV$4dhA^=Jm^Agg=IYgt;;&ie8>0gTXMB1&$eJs>CKGuJw)%>`0gD}O9#=Q4<O=O9?3}tBX1PDysgk``+q2j=sJy{26Er1;3;%WK-o?I?pVy?hsJeT{|5zk>c!3UlGk|e;k%AUlUzE4)-f{7Ulep=-c?n4oe6LQ77769I|h&A)(!48ojR^T#YF`+mdWy>>>>T#LM<?C{)&!ZgC)jHx!1-x9bwPlXK^XWW0QoFd5O6Wu**NJ<#-RDFY9$wPILawo#K?zahjlskT#Aj<mq&9hWxv)|%9!1gor^5HvqbJs%{$0qEWA7r-8_1~;N5DD~jHyJGG25!arg*f>K9o2WJ`oeg1dX=zh5L9V=BX}_$jWhqZsc@{tnB;Tj18$XqHuN_m_=KezzM~<g1}@ddF#EkkdgdDGx~gbJZnlEA^9qFamF!?ArG!MmQ;t9Ir4mZ&*K<0^penL+{>YVae#kR!x1KOrzGN2`3EXu<v`p*IL#eFe5z93Fo#A65p6^BjVPyLuUckvz|VN>s#ke>nf|u81N3;w-(3N4jXlH)<^A;1?jGvPhY-p$Zp~onl)RI^VsDQ=tiG?bpvKDIqp0x&i!_tB-f{W&-9dTfiWyX;-E)<PxiQ;#Fo>^n$;;!VTv$<>ykTy;-TNvTH2fn9_l>3@FAOo$yp1dBbA*14d8R<6JG}8Pm|SfsueLTO(ucMLUX&I)&@eVik{TG_i!u1xs$@~Nc(%h>>GR>4^bdb{2>*Wh<^KRVV#k^'
# This source is embedded into homepage_gee.py in the reviewed Worker extension.
CANONICAL_HEFEI_CHILDREN27='c-qB%P0O}RcGX`AJr3cj?<%K);6QOM8MNI;ZRqp~C#S^_0wOpQ(ShPX5CrE&(Zo#hXY8o|!nN+ZR@Hj?efAq{?6w2xx9|Pb^-)*VuKlt0+JE$e@Bi@kzxlym`>h}Rjc<PV{m;Mq=C6PI)1Q9xqwjz6?azMj+rRaLzyJR65AX+n_m6)0Px%MG|J}F0|IK&b|K#;2fAoVN{`g1V{+NGL>XV*~Kls@XfA2NsfBvig_Lu+lPk-^x|D2<K^v%z{|K>YhG^O!7CAHG#Z~s<Fzcc&l>38>EeE027etiC>m1mUK->lMdZ?8Z4hd=r0kH7ooXMg+WzlXnj@XJrX`A6UUl(+lwPyXQh?|$;5?_baOL;TJ6pFH35$B_QP&;Q<jpTGIDAAj?Y_l17=qwl```S<S^#~<Q9zs)iFZ~XMT9Q+Ty`S$m|`Tn~<d|h1A^S6Hf)9-)scfS4UAO3^)B>w2zZ@>HTPk#2peL4K+^+vc>TKlc@$OCV*1-QPZBbB<YpjFLNTX{4a(MH;WT35CanA$DKrQCa@lxuwp>MZ?^NPYDEd!On2oKxxg`_kLJP%e+|P|L_RqV-a?psmM7j9Skvl09rmrJYOVa(^%D*>6|z*7XWzDqB$2%vXR3?EBuOj&f(P_N+NCxu2iglgInlyq4Xd<!A2e<T0iRdb@&^?pyctl)MGC-FNG_N7C<jj4K#RkDA+T_eulrpewb$?sN=%$URNDtTatf%U&L7C0jS6?OS73#=Z4etLyjoj(Yz-pC{`EsoZzKY-c@c9plahKFie0VJ(|rEzLH+?)iPKq9-kRKIf4tCa+X|xcTHOsJZM<RQj6JMvSh-k<wje^~rTkt)|(_6+A;Lx%o4t`Dne4mhH9Ycr;*OnO(u?`gC>myzI48);=B6W_IE2iZ*b!b%`&rKSh69w)wz<Ek}^<?+Z`3f5)0TGhS02Y0p!ywcWQ)t>*m}eIy_8VEt}E!|J{Fn7E5BwUP<O(v_f6Y{t)o_nNXjY{Ms$ddCK{hdrNSJZs#KiqTVoQj^^R@4A1l>uGlD+V%vF3618@y7olP)TUi&RjEu&$lWY>?e@GcwVs@OZLYFc`FbXn=Y86weTQ9_mkC<Z?;pNiZfhT9c+GJqHsewD9dfciAJ1L{E6?(npscMT78b!>nGiHR5te(kCt7umE$Gl;_NY+tZ$ZPZ@K3S&z7$m6vI)eVUR$u{hi@UJxjJ;1&Fr)GSH&Serft1ZhXmL<E|6kbqc!`zX=!5Br2AD1_S-Wh=>2NbnRD4+75bu>;BBW+0R7glcEn6;Mpn+t)MM9sbA;U*8wtPX-@&<_*0eidM{fZ(Sar4hI#VIQI<wavc-*lC*kL{*w><*u%#QN`#q|CiXP+Iyc&M}o6z)A!QBO+};J7d~n9~;E6t$Vfp}&8Ij<#vSZ00Q(&#(byq_zdnn*OZMOVL8mpfT>m4t&XdDV(p#4o?^c`z^2v%<gGzwR5R@mopCisR7wGM&WBL38p=5$?qjd0k^l=H)XZY9tvmXxzw|knO4~AMKdz${TP_2Gquglw^ZAi@@l6-%DwjUS?zP<;U9fHtQ@oV^4pr=0x51=!AR?Sg(Mtk-2|m{t+io$?0LFo1e(u`r3YGMYCXHfhiz4dc0jfL4aK`H7Myd{>?{0L(q5vOcLmS3mezzmG7A_QcJFUky7$B=&s@?JIL2qUD{Z?0`#w*<(lex5687O0V4-&@quQF!)E>}bOMf}%FMT&`8^gTUYqtp_&IHfgw}7#JXAozjo(bp3y>;fS?YDqBxW`*wFiqz1ib}bH3JYNiu(I<NK&kGBD#bQ9@1gfAuAL#kW9{Py+rdWQIIlXc*8O_4p|{0^11@(PfpvdQ$}#N)arSA%^Z1P5Fy13@_BVU;+4caKhS_d0WUb-&HVYCDRrNbmoINakhqobs=g#&_ST5WCSslm95x~IM6EZPX*D{A7%Zyvx)Av%?zuN+uaAfT*unc9MJTqk<A;WJ#RabkeA%kWNGdeMaqkLu?@t}|uKCr7zATwkR7|!;=u}ft`(vvWi@Jk*m{`1Fhga7X%1H~c(zxeZi`M>||fB7^r0CQ)^9qssTpN0l9rfT~u)DABT_SY2}NWYQL05mTwfUQzYX<;i=S%UDcpDP$p$xU`$zV78S;4I1DgEM<RK8*XTgVMS-25h&dN$`|=ggmgUrIfLnuf}|+7Nnh^j_y66!kTmqc0e&fl?|2qvMb?#$kN3@olS7ex18q<KVT(c!%Nkqk*@&p4GH?)iV3=Y?;p4{&%H&;&yd}paK7GK&@wo>$qri#pSt(cpR1J-vq}1VI6JQ?nBZ(pX^v{QfcY&=!@>9WhVe%Q4HJx^7{D6I@4$)Mf@$U{-9NdvFpcXlK~iJ~#?*}jrG`UCBVb$gE5K=f)Lgr^bb?Qtj=(GfgdI+RfaiHO!Lv`J2?bc}=2*7-=Ce%yy$q>8S^)P-FqV#9OjlvTOe=cv`Pk3+szX1I$DZ{ZMYyy1PN~BS*0Z`Lm~b{^Y4>3hIAFV<0qJ@WX<)Tz04{oGcC@a@3u0q;!(ha5((&;gyA*V{1Pg28Gr{!O3wB9r^*mL&H^*01zz)H}d$K^#&z0(p?j-EPa(wGm>`Lvt#2WT99#9v8yM8YO^P!)Y==XSppy+r+tfkvajIQ-R24?LF_=j82`VGA#9*R2c7>BWY$PmPzJhs&6v`<ARO1+m_dJE`QQwKQ7tKucif`xnw#YLJ~1(=WCJ`1GaS(Ac0Fi(8I4b|Ydv3J1#>BN4_BEdhki?Fbo{SF^i0b`1;08ZFB;*$&J$|oAsuH6Vh&nLPwZQ~(sAZ;*`FXpvQxOKoWyw(uUPR;me_r)``U_E=-A}JY1)!i4@vU&QA6CuiRttafeb&RAu?bg`Qx)7|xYfnO9m$RViRR?h8aChC~ehd6wWF2BL-`GS(G-&AU@Kx`XG9BFgcCg{E5y%K~*M^y9-Dd>(uAaD_Bvsu}AUXGGBTig@U>`OYlr!h)E@!xpT@lyeQ^@#z`9#rTKs^(J@TNT!VgdcL7cXtdFzwSE3&g$^SoN=3)(N^J7;jUK<F@HS)x1K?UutJ>*Q=T#DCbhWUJEPJD>)<bRV*1tW54>tO!!u>YUUTaf_WDqjE=i#5g#~<5I%|t5Z^pI=BXw?948-DbX6)MgO3g?=p3`{;j<~wJle7W<tB>kyu~UwM|ZO?0p(g1$wsur+$<c2x=<hPHC=ZKs>l)@QMxO1H)8)JbZ9~sD0G@aH|r~o+2^iY==_E5V(4JTE@|Y$hE8wfC5LWx=!l1|d+6+k;ejxq5QZSaphXnsz&=qBn)#x8b3}!=m4mr_t^o<JLg@=!blH}HPTt2c?q!i8tSRYK*tCx=T<FW95hM97!``nFJf@zh{_45Z4R}F`6n%0e6O!p8Y(d54v8(S~VR*ZbYr1gU7hitLAYt4TLt-rK6Sa!ZQHv|$wKYA{IrdPncQpWCHrbhxmGOWZcs+*9;Z>ihn7X|O8NJZzhvn3Vt(eXG{cyHxKu+e2VR>rdBBglK5m=H_OC4sdIVJR*^m=2O9n6%1ywlRmwnSuD1EAa7q*m7Qm#&mg-Uhjr@uj5=yRDnYHJOOoF9-kd+E~z|3Jl`A->(gyWSu1lg;mUpk#`ThZH@%Co&p6}nl8Y3ugp-%W}L%E(9>2NKKJb!lM@m=W}L%$&~yM2U<Pl&|2`x7RrT0A?SwB7q__fjxmtoe<L~2Q!sXw?vo*heXv&dHzls9Z+M{pRXbRl`0=Bf`z{zq52sy~8W^l%%8gOp+O2bKhUysRJZ9TZD$wokF>8aYfUkTCd-t|<?4lKlMWC?uyOb?b<Ryq!+qDO#Eh`2F-c!NpweDogePRSS1r(ZeBS1ro-zy94n`Ng07$>&kNjtAL?ZG+V`Ka28V9ra@a!5pZ+#wcI@jYRpdea7~+;B?iSf~I+2C4jwgwIVjh-dXs>)6S2!<kTYuP;MBE+vL6Suz8-lM{(ect>XsMcFhj8yuB0%+`NZbu}y|SRb%HPc1PL*z_;wEJz1QWxo(0-crQdLx|_4KcisXRU}gX#XS-d60hO7jpQzg#0VpAx`_j*Az%{<fdf4&p(Ul%M%waF?co3h-OvHLLCXfZ=DhOh4if#@3jGbLbbMN<tC0ET)8OJI|iqX#IhDg>n5#iX`VU8nvwu3V=`=-M?7s3g%_F<+JwQD@F{z?l!a0o&NBJ?;SA0_r`B0nhfoMK-q^3FnkF7^OJpE2?>L%%fgV<WdW^piu+I`+jsciuy9Ka3B2C87|-AmXS+6z2#dBXKMx2)=~TnmE1_M}(pnQV??rV^l#@D~yAEC2|(V+QR5u7|#nMfKkXWiZO;!$vBJ|#66=xX&hM%BC%oQHj4Fz(c!PelY<C!7_$ze++kciilc{d_b5;wM)spzK$ty<^9^B!BF<?<S&%Sq5+qu}%uJli39~;zwkXOjh54u`ffZ)F!W>zcRg3d*VdgH(^+nmiFrOG_Aj6zxl;jMOqG1*_%)5q}+Ay~pW`m>jag=WkGt^(nX-7%$Fl!#=*~83yoXd~0{~=x=L>Ppagb>6qvgRD~k<9NrryF2R29$(zIGzLdT#jxiC;SJy=;PB0yveA|uzNI3`lN$%1yz`Btn+*W3V^tEO%*~aSBE?dFYKEm@N7?2`+>9K@ytiZ?pwmg8OHEooq+_<Sa(KXdL2Qx@{K1iffA{`?Dsx|L514AkAw}-`nmNz8ZdkcFuQmfTtQYi8*g_MSSNz7^@G`~a$@>x{1+I%*Uw#WNLDm7yHKBciGDzBou9HzVHFV>Dp&BlojMBg*?bTnsK53-5SD899?;dg2Q=1WBdA`spqF$<;0d$to%($!Vw{D^1sJcHpr40A?8-(U1}CsCZ2mhVD6DCF1WpyXHx%HA+BZk$CEXVX{8GqK#5v2o2LkzXFOYQWP$+n#{a+K}UytE2z20%+`8#qG<%^Z}x<gv}t~k-|9T2cqPz!r<*`?BxBskH(&J09L+QldT(|JlP1^)&U09SyOD$Mq+Oz5;ck|Nf4h?K7&SB10&@vldKC3q3$^_f?Ir&Y|ZpWWSApP^C>*lMlbOJQ;99{5*pR{#e^LCiUmT}g4odO+T<JJ)n{^Gf&5ux1o+Wo3=M#N2gLz<So%?^`Fi3;2e~ejjqHaKOyv^Y<i$rJ+Ob2*j($sZ3aROHS5ENWgsG{YLr3RpG^5Z2&=6X!9BQeu~#wevb8eKOX+q%qJa|Y>~fC$}QmHx-0D|DwLbITIjX<le}5X!n#`zI<3j>V_BN*uyQS7-`<EY<?FOo+ZcGiW9Kj1ND7z3DM`)#9*h3CXixPm`8*2DKpESJstN>H?V~r}lcyjKfic^9P{}H-!?$-maqK&2RGV~q@%t@UBXMU6E|e~X<7wQdf>EKTLSE*oH7u|phZ%W-Zu__tO$njWw)2~I%zVw}6->p&z4nba2S$B=ai)|^xs($fhP`&D3P-da3aNp|-cN{XR5{gkzh8pKz3;#R2%B3LyzHnRt17M_E5wA@<Z3pzO@=#`;K<8A(^PO0EBamv7<g4>(m=bH;xVYGC4RpjwpP_;;;F8dV#Z-8l3HACV>)kOwAl`5qn@bc<GTzPe??63nQYGC6zz07&R>5hI&Bgle46c2X(%F$HFYn=_}%^;`eE2>^c`Bm9flvrResv&H{ji05d5v45z#8oy%a(U`!vCIo<7WY$O<7NBW7Efv8X12pVJIl@7KU=7PF1oI5Pq>@LHEFfzze1|IEyqI^!_H3N~<Tr>slC)4C=equKf#2%z43z#`h41~pO5Y<gs0%Na2(nZ!z7#o=-9{HXxJ9uuJQQvw{x)2!r^%Yd@F4$}iCRhs~6;d;*S&z3$ERJ6MRyLji7HW;4bI&J_4l=hj^f;E*sCdIU-F*nH_qq1!j25*+RQeCxt<1P~Z4&S%w_jD5}bjr4Ug!k*k+&BbX&Wk@cw!$>w`A*0PxNrH4aVFQ|H=GiU$X25UL3z$1v7Ag|?dBdam>V*Ow@$4$guE;d3I(GPz1?IK2PnM*6>5HaswXc3m%w~#?)j6eafCHKY?j(<78!#;feh^4d+WjiV*Q>is#)dM;)#a6Ho{~Id>~3@uZ{TEIUYR13=P;7)l9uO##!eKE?VsG=ZS7`E-l`JsEytM4p8=63*LlXVxJp84~0ANkL>sE$_CLjv{ZaLmE4c#s1o(o5wvBfXa)%P<9gl<BTkkBK9;>Wl;J$7sAXRddr1c)GW?EKU0TnalH`%(Q{IbIgNI1r+~@OD7O$g~A_1TS76De44_9io23I|wkAN+U3^yG?P<hSP`8sY3K8MA(nF!GFj>EQF_`X)1q=+_Iz`r!@7#f@(1X(&{nr1_apz6?Kwde;ymiELDi-<49z$ozC0Zj_s{P9?M>rIwI_U(%KXuA3Ikoc4efx%il=w4-6yzIIAz55x^rvJ{va|^J)r=wSjG>8Lma6IR6ez&L`Q#Vq!sB3n7{Ilj!o%VZI6ay!N1<;}6WSWh#Jj9H=z<yS21cUO7Dt{0L$I3oJDO##W3k@?Xwtr6_LELqR@fZPjP&=x&Wj$cVeBI3LOAVfZwgh<;$#k(DmbtC;8u+JykP(|YhE}u0AaViolLIj`dN9tR+YAQ$D7Hvj=jQUd(jRzMOHRPlP*jXYk|o$#hpUN#{xA$!lix>#T5`do72DJLaH;b<ibib!3b?lbO7H_{tZJU%*LQ#IvGb%j4UMw^Zf4fngxzQW$wb7dK5O?8h=mCs0n5flAalR;y+0@rD7n3p0Ie;a#jLU^==fPqvWhnYkDILy6sk|3gNnrj?bt2Qf`&yv2=P2_`=CH@;jR(WQTy_D2b~L7EMu#AK9rrtuz=EMuL0#H3?C+U7-|jK3YiX#=^-DH&If#|-2?Vb)f(}KVuiIPy;jfkjk88t|4_csrD|I-&?e5egH~xb`1VqSW1QD8OPr(*I!mz9En5UNCo37y0yDC(gZA&mktDG1wwH=<R<?p*EF5_t$sq)ob1kXlFgGUU<$y4UWP)D?A^oaoFMjG<)A`T;*<b$WsHU?WD+b}q{wdoN!7h8w$)>V?jbN|x{~herw2Bfb2JFjZ?NF#ogHJ*I$s&h)^-;O&oWSu`K4|xSW_QN#O=I%R*#bm{O^sIpEQk~{3<s>QvVYHxawnqf{eECHa)e6T+YM|2#zzCMscv(!6T@XdEbQHVA?z;$WWXTY=L7|Yaf89CXQIReO9@hjC(Nb;GHPF``7wd*y|>{jUhKG|XMYMDUDL22uu*pe5*Q*cgWv@uz<M7JyxWEwxE&nyM9(#E0RmFZL2-Hu*gVysSWDIr{4aaENleTBon;#aai80^2bR*3UkLt>s;PyVan!%~RB+yZDD&tt8v&E?r)2;p>E?b9oGV&t$WK4UFvALjx1e<MRS^|mP4AKI{KsIWRAK8bXZu<Cu7o+A%SgMglOM?0e%99d#4q^G5eb;u8P^s=?6fPygB+RB12HWv0Sr>-YRX6Tnk7N*BiW#-`rpI7ol@1~an>xQ*btGc$(V@{2ihYDvT{bItRNCrOYs@Z3J-E4I)7Ao4ldN7{Y+gdl;UOqc55l;Jhe1$B_>bSjh%rcw&>?5AJ=k3BIj5IFzc?VQt5q^6IC<9DRQ#O%B@awM4hTg(X@|>Aiw;9S;q%nq$R5r?oGDESyZbscy=#ewQ}+p!nKdl6bOJG?7lejF>aRIDnt}$&hdet<}^nl&H}FLZka;hn4DN(ri^f{C`%8kecA7rTV2Wd*+eWg$=zj4a?l4^@dQIO7CzpICzM-g6mrQ$)N>(KT}W;h(cy&zdNJi*z|j|y`o%PW0dHVHGZ@kmhD3%j^<lu37?LZ-bc`W^V?_BFP(+55k|7D@S7<9kqRWUHGpsHQ>Jj4##<1owLQqGD>ky+IqPjyIc!(SivF0H<J;bwz2>1vxA3^LxOn!{wk8uBCr9fO;5LP2Z^$TIeLs%mb6;*^)7-8K;Sn2Wq%q`3Ami_O4{TKh^&;HXd{>5K>>6Rf>)7KjsLd<;qv<N2=R`G_3;J?e9zec~T{$~8Lm?$fx)(XkEK4<R=>At=~5EfF3MI2-yX<0;b7V@G+L~0@RTEx{Ble>j<a1nuANI4gi)P=NmArW3kofnbqh4g$OpI=A-7*YmCB!eL>VN7I*54$e~59X?CSO!BQpyiA#aeF%ay^L<w3eV9kKrqMd{SIv7cN|~CS(guaB>5MOrg1(S?>61ux<4bgvCMwjJmC~De{}`99|2y|sH1n}oC07al1)<*G3J_<V}k)TpDuxc%#lQY7vW@NSCj9UoZdlM3aW7kK+tpAf?;7!%=li-Os?9Zg;Bpznk;WII!hcADQ|(*JadifnKG+a?t~yWr7KNiMMl<KtDOF-DT=lWfGDVsQDftb+qcF(GFPDWXRp9S*XI7t8iD;gf+cQ6@8yKmV|2o}P}*k-&O+ZVoe1l<pfM<9CjZdycp;-loh3`Kd_xjmv~NM|a&h+3wMW3Xv$tU3$bN04Xq*<drH#>q3ztlP%$&v%7!UxSOWwq=5co%e_SpL<y)uX<c)J6c6&j|y_^|rDSeh5RBIy<gZkW<;?+gQf@5btj9kvy1V#Sp^F7KRXW<0z-wuP(MTuC8p4j$u#+akbm;hQ+Mjik*yA+ibP{ur<glkIM(uC;$Bpu-+&Y!EMwyvJs?ZJZGW!zzs6d<d)ymn7Nu?%P~`3Az*IqTEX(;OA$f?0)vL&8%ymPT9S8cW$1{Wzc0mEwfg`X|U^l@7}E93W9SB9^M|lN!uhN%Ar^!XpSbqG|C2?31c5Uq)xmk_d?d={ZxwwpGBMY-!HG`<hix=BWaLJcLwggLU1ZusXoG4I;si-cf})S&s*K$SncUU=xARlPpd^ll%~}8v+^I#o87m1EFb6*V1)O*ateWR_bq^YEBi_~pp7{jZpqx2s!rB|lEJwo;4U%2(g-pK7Zbdz8Y$>jc#nlQ_96si$C&2*sSrfB$RAGJty>_lQVP6a-f(WL;65x0g#r5>&@H3-VoMS<gIJJ+d+QMTq^2r}wc9tJG&*euG|lb{1!Wx4?|@d`RQMJQYUfh;Aj7s_)0c(0d(+R@ux+nH2#hO+5DP657Qs0s^j=d$SlI7<>`DMW_wsfMbF0Eaf)IOHq}(Jxa@^Y><oUie&NsIN=0<MkS8VrjlJT{7I2M&*-5@BtMu2ft3to|1W{;p9?Y#wLBVes|v-DTmHWurw%!Gt5vTZDymdiKz+;fh&Pw|xi&w0NF_LcAbc^(Rt3dUy-ziY1@M6b-WgsZd*HekIvO?%bZK;)NCEnz(8LUytP#Z&fMAckObPUNDVsaTf+Ec=qS+ls)e9S(i-cTmti*c;IG`@7Pfw8O8AZDrxK^AAp*APJiBO2LYp`(&#8erEcOywxYqAGg9EnGcoco$*u`*)EltBy&Gzt@`50a3qDGF@4x)I8_tWg>H_COJA^Ey%v?Hjb~oxcMqN+iL!Ky<mJ@w1mtUKoz4eJQfrNwF-z(_?;OZWU?8~sBA?#^%+2%!WIuvtahx=|R;?R<NQ&wxs~_4`&^*_LrnMu0XYmxRW^7hx@N3(?M7}K#2ZhvaEmo>8%hSWC-VX)kWf?ct3%)-^BeKyzA*pUFncWsFu%*g&3c7QA(K*{Akp209{m9#+Z9GRm6rOJ#(zt}D*A?##{>y^0_MT~kqF?Y6LEsvY3{5e1$u<SuQI9labc<$j{G<XkT*z91zya=i<utk?hLRk+V2OLxFoXbYRb9wjN|t|Zt<7WF5OeL6z%@o@4NO|<HlE3sWxx*}6q?w_+;yCRWA8kS$X4-=N7=0n8sS*?^|<wPsgj+ph{*XZz<bz;)W`YV%Bj=PyyoICGzL{9NDf>>qH5^9hjRun$gYnKCF3~cdPd;6@9Qz}rb+iD_`H~fBuJ0dxK?c?az|N7C&OJ@2n48K0Xe$PJq&2gY7@;Aq7haE+UnBRxFvh9>d>||C$^FyE1p-$z!o$|%441Hz7a4-tP&q_j=Hr@W75}eUbbCbnVr3W@lo3&!L$Plg091aVRI7zLADjuT$Y1;7`WRb06DTsVS)jx^wDr?r*X9EXqJ*7=aX)Z=deoCzGS^uvbS6TLqbxYESk9^x^x8$U}KMJn<edaELrms1T=Jx)#+b@*|q&UD`)TTk8DDop;iF_vs`n|CPgL~T^1WmjAn(m8@o)whmvF1C9*fjzTzXwUY|^e8#5PdrM;6Yb2nB@L5_eeXckdoF@+}Tg@Lqk;H)E`F0#ExYWr}&ipW+J0-JVUDK*Qu5O7>&Uy|773Z5~JMQSHIkK=tXA=WT#LFcNbG=PwrfA<hKuX{XR8j+eDAUKB>b%Cex$kyQ`Oe;Drnh`)HYyejA_5uLpw_9MPPk8~$B7%fd$_?mV-$6uhkq2V#53}X%cpwI@fX-7Wjh$=!E9Jar3PX)ijxDFIYcj1cyl%z|3a~+|FA=$lh^P)9A*F}4^5N!)aPNCyU)dLTLGE5-UfwXx{BD9{i%NC{4k@dpc*vKxAF5h7hHGsv9Xi!EQ^b@=0OdLD)-o^gk7bofEPj*Yo}GrEF2xe?uvUyuAlA?=j2Z;k3fYl`!Oy$<8hbQt0k)Nm7;<JlMj4=9rWPAs+jlrXR{Mj~TDKiu*ESeo>*ra0s&*)dDeY?yBcYcS3nHSzR$Ei;dww<I`fLOo+ioLf(TJH04M-r+Rthjtx@|w$%~?UBZdN)8Ft)WysF>|P7+!nr<mp9fJxSr>cZ)y6W>Z8a6B+S=`(ZEWOz4W8m(L>sQT}$wF&4OkV9em#h^YW0w|Me<><|a^?Xqn~f`V~EcD8ciQYz2}%g$aS*ZpCk9_-+4WKY_^SKnm!Xo3beuZ1gpD<pizWZIKvwnh}UEXuBme?>#hJbPZWVjA(7vS1J`YlIcaAko#&2=A)+un1Q7NCre;see_Bc3AS0XrpZc!oanVB%8@4g?q6={T{t5Ks<~H2dROw&-cW9)U=aEG5JYuVH=<zKI|zoQF1-e^5J#@>7jP;yKk)U7St2lcixqUAqOP`oI(@moFM_$eE*`X^DVe#pz~b+^78O^qHrWwR_Tp|>Z3HobNFEUt5==!7Gv5S)WwWktH!V}mR`6{dratsN59u<RkXxp?N3k+eaeeyLkYV?mg8GyjavL2K}h7)HNg;{24>7E?})xp%EC=>9NbD!u@=pi%OkrPC*)eo>t2<I!p5Kend>@<xyMX3mP<$g2f$WdO50s|UPM{8wc5#Sc1y2+5HLPtYqGDCBQ+%6L#WcuRl<RFPM0ZLjT}X$8etvm7sSxfTz8yaeJ%NESo_!q(#vG@1F0$P3H@%9h}fPw3qsRbH7=W(N|09la3GaK7~;AyVwwr5X+koai2Wv{%Lxf~LQ0;H#3!Wv35kMYYN3dXD5Nin36CO%q==a}<nj&Ke?z|DkYPCFB#v2(1K#71DLLj=4%wI^`sRr4Ipl{98KpxG>X5ZM<hc%+u|qEHn0-5->kj$7Lq_nBLp&xOk4VY`QuB}nJ>*Rfh}J`9_K3?pB7cwB;$wdKkdZ#(un$S^BbNM-S3hRrkGT6Ivj4a{K-5nl>_8CqEQq@tM12v$P6~1Fg|J&g)ZgI?Jm0SjoXpN%{!jno|M;_i_bG4^X^1Q$AjZ%0XTVAL$&ZM)U|f%1XOF`68v#xtrm2`Ox#F%JgTU?(d<$8=d!$YV1-@iyqX6q?PtGfqas@?+{fC;<1$D<D9>(p`71So&A94P6^P%)Mji7sikiAe(Ro&k}oam`)U|bCng~Ff%2>j6U7z(K$1I~aB$mKq#eerX*HCvS*bl)<IVa}7ggh^v*qe%j#eQQ*q-(^2v<;z<z%?O_3ASbb7Ze9f-<h&#EWQ@2`4$_YaCkXrd)*?(g`-1m5TJ^<Rwe4?D=DrwZWtcO9dj<6T5039T=<NTa*CVfv-FqmMm>v)1!{mDUaTn}Fo%G;}P<iv}GdykDi!BkDbw6vX7p~{r(IgUC8Uc^VUL3G82@LRyD>cEc(qrfnmOpGr2(h?Vmtw7njt~}&*>CjFgr<YNcWp=Z)|tZVIa(jN<FWIdWLCAOQqYHZmwP%xk*<TLV*=1tjxaJzk`$ZTp}ZK8ZjU|FP|hQf3d>ePTYK{*8p*bm+BitJWo8<Ctm{(CBY^m>OPDAqQd=UltamKqakL--dwU;emW*5h{D2eWpu2YkPZoTPL>s1d$haiIyZ{~OBLQ?6#=1rn_Unn~WkTq#pbDW$yW)Z-$WPM+YJ0BjGYP^KJkGs91{D<cp);f3aSFGg--i{g4mNNq=k+emVKBC?w<uPuJII-?hpm<>9E>ce9v~TJk45(7gwBj#22rM}@5grb_a0b>3Tpx6aw|#+PuJX%#P+@ip{ZShZtubTQavcYYc=Bt$+|f|{uSVDw?={>+f!w76>mYa;@k0>p)E*;)uO(gdO<Ke-?`$fYp%#|eg*l-pZ)%9QgYs+7(SXQ0)6p1jaY$%C0&ALI0WdBM_5J1Demu&64nfr-q;!ZpR;ap7F~70N-4!eTeYA{f6?j-_xRl9#wsYGG?^Z{H%HPc>vuCn5q%ewiMjlH2OMh()52W5ZdK>f(=&C$=P;Ju%bAaRjuJhl-ParrNvh8xtSQMYC4l31u7vnSyT8MFSZCQ@E4Z<&v1_3l*L))fy9E6j!6dxU24}qYeC|dYSOH&aNWp@>1DH*QA;DoHSQ4h*nmOQvD@BT}7<)TjTJh{;x(H?ONiUZeIX(h5VXFf78mT+pY-ztd%L+t!hH42ylU?_dIpQw8T?{_YwD|!R8$74di_pD^t2+Xe{_ESp+OQF$2&qd3j*EcnvrC<0H{Tc!cDe$x^al+E+G^DVmZ#gjTax~um1`i-rW2ocFxV&~jc3;nD^VU<J2;zqWE5{`@h>awg<wcMGOuS>YG*n?hV@w4beY>G%!JrqFzFO_7>>MEP2>M*IpLLySJlg=hM+sNFhn$m80gPI(;><_#$|^{?hyMOqQyged5B1lG3*iOJw(ZexcU%@A7b|duzyq>5LOd}^#@_WLR8@p)<lF=6mi`}Sg8@#c0|=6Vf{!{a1vIigf%T;5lmP$6P4M7bvaQXPgMC6)(VByMNv6YT)z|*JcSifVNF$7g%#Cpg_T}mZCF@M7T2Fe1#3ZlTT~Ah70`thcTtI6T+<g-0fu#h<s6a^6GNubl%0GSdNdjZoHj)Xu4=0Qd!n5<h#7)_UC+Jgf2o*}Y{2JI(*fi~N)Q;5Y50F?viwPGhHtT_oO}sZ_K<E(rscPYGg7qUg;6#|bkcM<QnFE33`JT>wa&Tpa`f7)54g8r_D3xRiXr7#v7tZ`X-2GE;F0Ob4pWb7$7iYWLrQ)ccICa6b#KA^iCTOSIO9bRVj<$+yEe_IzX^#Bt>~eNB8X}1?zKqII*GDmXCd4dl^Boa<pQH#lKy1250GTa2XyZX46ETpfdPc*PU}<j-fY}pwoDd_DVw(4BMj%TXw4VV(Z&F?>PZ-3-%cl!DGFLYAJ}KgI+>GhI|H_z_*R&_vvQ=&Mn`IuY(J|3_9CU66;3q;_gOe>23!)W3Y?GZg&PRW?dv~te&7LWN(w!+<ZXlq=1BeTgh@m6{m7|XexCe0?R1cv&U<tFsCiTFN{>PU*g^Iw>fw!LaB8~s*iZX2Lyr?&BaV-12zWm1XN|^)8eNBre|bsTb9<RJi%eE_NYbT-RW=Y-dD@~m!C7U#RPE2O3~bJ87we9HJ({}x{A`CLKn)_lZS2}+DoWYzNzknqubys*IP^_L!E1g*(E@GdRYg<%0pNURFBj9Ns9wVM<TK-yI_3&+42iHNnK3~FUmXc)iQ7jlVv(PvTJQ2g)_^Gz9fLEG6k6mu-kXfgGSopUv%Q9~7M(8dxf<>g+D?>m<f#3t*^ItIe-sfW1q@3OAydHL6cRqg6j1@GR7gV=6IX>)S1~zOM5h%JaD|Lr5ye+X3Kr6cg~VeKQ&~uD7IL9Q<Y^(@T1?OuP`Z7E1TLVBi+Sb(Ub>LTE~LJTxbnV2t{2hq#RPsK<zGM&7}5%+M}2hIuFO`B3Y8&9j!h*Tf7?EU8CSbhm+m5f+c^zcY4a8g*C6of^S(#3#<l=0h~p6kaPPKZn!0kprEC_W%53cV7BIv&ZDY($<3v6)iwBi1jX?0R6YmXCCb8AWJz$XZ6#Xm(xqML!O#vS29vAhnVK@47-2!Lp3JeoKM9p41tn@M~08z!QDwtoqIud@f`sHBK4G36CU#_n~wx}Eb>!Q`d+R0aKvjAsrf&K#R+-T)FN)Ro#5_I6xo~-4TEFS>Wcitb0b#TiBtj;{_q!&=qc!*{(px#+$RDBcb!0?(DIIij;Lh99I1CHs6@0yB*Z>N+h5&+ln!21Xtf+@?_uxzZX5*=(a2egs+xQIa3-kQOUF2>pJw;o-@R*%zw@|iROCjMQwc&K~?hU{;QTO2iILE6SL!Fq^uuPINq^`VDq2BX1#$Qv6nh^N2zz%%L~gLURHdFoibhEb`q*H=D7%Z833HDSH_`Fd8ol*oAj8oy8$1ah)i(X!!`@#G@GXT@N#hdoCk?1JKVsJal@8*IclJxb~@>Qxf2_rp^?EJKk+$Hpa5EZK3%)i8f|9js#rU?W|>v=ibedTwSxZUQEs?jgM!fP?;$XxfI;;If!OO<q_gWP)*y>1lN;OhDeo2KM*t(xTQ0Px1T`Y_xiK>+bp1SzL5_L)hCfNN{?77&8J<kjH>@`wkvL(Fj)h-V|1Q9vR@-%EHMTA&V2c<r?OlvCh*R%nB%>OUArj!QB=N-OG<)4cq+|WQ|^@$8j>jIPGFtcz7@MYSgNZY!)c(>vj*puAQE;R9h|fdAs_6pcDb|V98$H%ph;Br#0)f{Mfniv}R=~zoleFg3mUnmU%@IUbwT;Orwr+_82=*T>}=8nFG5V&GW=d9p{jwFoeS(_FLdzFR?%<XPuUW-E+~@Mn&xqjYktZ=)eO<Gn1YTDVpLY)mpQVb3w3R1Oc-p^bdm}oA(+Jg%xLN`w64|!V<nfb^Xflx$+S{_rLz*Uj)2^T@>1bO&&hwgC}H8%+>Q<^789K&-LE`dhTmoB&(X}Ek;{!YeqU3!W7SBT_H&xH_qbjcLaRqi=usQW73&hIWW`YJsa62wkkfAZo@N10u{>3xBm_WPdW(RlyCo0gxtyj3B$X%kIRm;XT-YQ4xx+1L;LX_EWO@=6vE<f4>)#y$R`eVj#>(moMQI>8~0MZX1yRiuX}UCx)dNIHSrZ3xGdtT&v^|(Or$f{oVVHGAhpmZO)LkSC?>VPuD224*n9=Aw%`3W>Vp<(rxSU9vI*)T3!c}ZdkaL4%gTgu1;_{uDfoK7D<B)9jU<KstyH3|qVPm-w>vJIaOvKR9oSpcE_&v6IgKcgr$<|~+I*CDSa!#)ZGuXE4)yOmktI$nk_P<@xXp3NM6-<#XA$nNRvP*iDCfR)PY6GsKJrMK+Dq^t{iJ>7t1@5BFd3pb0t9Kq%lo0{C3C+zAyKJ&_ZT3e&tat=)>o4S_zEGxMQL}$6rh<1{@X|ur*k{Os5NeTT+-I2V|>(mgVWN6QLSZnPKwq{c16AyBKyAttdudq)Jh{^&z*A8b4t)3`xZ=Os8LrvR6rDz(~hf*+g^1LHz`5#<xfPc1W&h*^sIg&UgJr&FUUQvh}XL98g0X1LEVPBgWRL1%~Y{P%Wm=c^z<{0gT3&a-ixK!rFgijGu1Oc?4)&?8D`t8)cW-_`?IxHRDZw#<6}F9yg=&dH0&0{zn?aoCkaA9QVgFxo$L-Not~Pt_#OIbgn5(DuRS@>h&q?)Q<CVMOWpRWFsAOUb2Zi6)@g&n8U-7%>Mk=NV}-pQLE|T=W-WV3oUPDcAzs>_O8m@u4p;xjyck4!RJ+HaXP&kJSSPKvO6h~*?7M>S)wCtweNXr2_@0DS*`?Z6shwQCJ|Yj<Jk6ALKXo>AoXUMz=4q;0u+(M`HPy=<0f=D>oqwkhIoT#d^{XOxz4qi2qMQ^<+5Dh{XQRF!rP_d^CRYf;SScw6C_=#aoN4FQwQM`%{x(xjRhSVmt`ARJHbHqOy}<CPQq(ZrkXL{CoSNHo0rsyEr$q{hx0;Q}3bH)bvX=w48Q)%IaW+7i5b~1QDMK{hj(EM!2KyRGkvmol*!LR>A+gZrF$*Zm3B;uN+8I?I0T;`yG#=dW8u9p<cwGL*@{Rl6*wtNvr<)RC3UlA0mSu*^y3w|ptt~L}5Nm0~Gw!A6cJB>~DoxXc?E1MEF5ENgY|gO4+P~*+)@a##jJ#IXQXTWU-5oYTyJj5A4HRU2H3YbVdA=U2lWxyyc3;|$L}I38g1#ik&#)0y-3(b7d%riM7)OxoX>m4hU-{)c-svdHDB|z!aD_#p^^a$ItZh5Pt~(-{FR<d(tA330dVN^)`I9Q6z~+`4LsLjfL2D+Tm%c@^X3y*guCI~3%k|`usHbvU5eCXr`w>{fY+9olfdkyydsj6Mz=u82<5yF4eLjW)tXcO^0|^Ma)yNlBe>O5g-imi%ppsq>maui+9y;Q%HcPi&*2j=zji+_k?$24}!`v05eb-t2!&;HkqS3R$Ke77%Q&-C?S#xh{VQsK{mGEL?>m&Hk;(87R@?m(}OE7C80sIiV#gJXr2v;&P0h{tmlK7%Su+3NOtJ3Gt2$u0)L7h9Nj;TEzCtidF?Of`DtzU!%Iui*j%0}Ig)rFJ5Zu{QrQA0e^pj8)4O>UdkNq&uVRBE=c6H{T@03WywAy6B@#+$b<=!|&p`4}?`^pw;QY#k$7NmJcC8m&F6+kbXKzkMk7K^8}alMMAa#|z*~x_7n4WDjd}_M~&A8*9o`GXlOwHd3^#xFO4zmNm<+Ljn>d-r{7|t#qx!Wc__fNvIKI`?uE6`Fy`>d4!ZtW*xiDKq6Qb=W`HOV|0F{YhSX>q*Z=nH*G;n#^!?1Yd=e&Sm|q`k+G+p#j>}e87G2NG+y1f1nWstGL>AcRD88_yk=`)jL)V$K!zA=WevksbI8`DMxmI`9Kw_^E=HzOw}3@N*3x-sZlP(ack<P1b27aydufSe%OE0-ljoU119y-e@yX}A4&&JD&(cbNtVAKRs_PgDxqs3nwsDfJ#CsMgXwtS?2b?0v4pqIiBs|VM=?$mVgu{n9r=`~v@9vgwfi?XmnV5DsG<`S0YPtuU%x;z3c;0;v*1TBv9T-Fs7(Wo51LdAc&0vD1-`NG&y4Ju=O1ib>q^*#f^?z1fK4!a?OR?(tS8p!OlvQ~!_k6UAcQQ+l8k#hgGFiI?B-nH&4uee4Tasy89d+87qCT6|;f4TvXv5U(y!>h$hA@#sYS=EeOJMo{Q3M4}8{saVqi<*ZBQfK6ymS;rH>gsajE~dzVZ#4&fItW+h#?3eXd#3-gusXZN)h&S{7M(duy174X)^3h8F#ac`d>y3Gvf}MQBTgWi)Y;TGwKu?_7;u1k$&F2H0*X7_eTvoszyCn!>+AipVy!-Y}`jSYCIctsttSFhTU+({<(3--MB|@)YUiYw;Xn8j#@fLJ)nc0(Q%LIxGQzo$2#hK9rwx(yK6`NxWfkCVaM;U^au~Siids3!_MVluk+8Fqlewpzt(>}>ewFkcn`b6M}6eO&hv4v`mnqGNggok)@%gU&d}pJ`#9^P&j&2sx8DiR68!aHUtZv*(Z-PFMuN2bO2;OA5nS2`qDT~eeuh7kD8(3U^Go5>IU#PVcSf1#RHMPZhHIT|o)22l*|m<~E5jIRIptb}gMA+DBgt%sz?>y~)&m$K(ewR!)P#D8I*hSt?fRkD_wLJxmWI6GLFd&;q0T%d1IUvMa*Pwdw@o%^B?!0UG~<Mv>NQBt?w1nemxu`)(Wfpo?5ig3hm(CVCxd*UO@JQ579u67Hmrl?y~8Q5N;-n&{*6>88&BGF$U+_@HL-~$NuBaO*#&t%7i3gSQM9TxYjsOB`t-4Bl)1WF2b7defe=Y8Rf_<eSsG;5TSs6^69ToToL(}^GHT(t=QJKV3Y3&#m8Pw<bfz2@ohgu~t^<gw#pVOyC?)5b)%M`U*H-hBKsrAdy6PvMWp+C^y0V+O`Ap^0y*E{(KTTxNIcZGee8#poMGV|*-TB9cMmRnh#<n7FGdVJjkfeDUv>F75Z4FMR<6?XlWW8LcWWai!V#Ff=7a4f&Jun~b2&{SoR!diRSbj<i2{if4Y}sg=l9@1#Xcn4EL@OQSn)hwMvfrU(PDwSgyQ#!3yh>{gfnz?MtaABq>ytYMV!c`<WSq41bY?yz_=TCvMlH%pP}O@dr8X=!G&F+EHT-vN8SHKg^gw%^(g$zxh!;IAal5(ktX7q!IFoNzfN`{AUJ1@CNOkrDU$k}3k|T|1=0m}^DpDbgt#%WLh>?k4v+!Q5?%LqV0&=iH&WP%fND|ESleab+)|C%3bQUYOeqNoPlx<GlhN0J!8+R7?S&CA@e8J|_lmf(lI1#b751^BN)@KZxI2cNEde0$9Ck|a3fnD<GQo|WG8{tt$aoeR}`N>LVQLvG%&Rpl2+{f9?`)NhoAMYVxf@J7BwzbfaNCf*bV%l-OQ}X^3Y@>Wem?chD+<X>EaXx0YHC7o+a+c#JwD@4PO8bJ$_+2<-*%w0Qucc$bbrulmQY6H&TtHT%XKFLcbTBj{)8(v^R|;h4Lm{;KTmi#_2YX<M5_Tm!<viWcUj%HP7k@0U-$ok8&>A=A3)4tP(4Zd3Cdg+-x+N^x^hS-Zp;e2ect$;4w{IM~zsN~%PwZy7AG#4bNf80NBY+5&X|dXcJuEh|lcg~Iq1c#5C+RcoHON$=dwafZF-a`7M=Jg+$Wx}-BHis3Jo7XUZ<a`1>A-j=Q4HM@aqXPqhW8-;E}gTtSR#(mH=PgN(kyJ(I|YPZcg}HEOC1umzHU|&2Aqy}xZ~Lqkb>fqHm?lNOzNRNptcY`QzZpyGMl|OlH~$`HA8J750La!ERnWJr=79|*nb~BlP>iEWClSJGK@CSom+O#I#BO%v7%7ks)TuQ@cC1XeCk^bNdR+I1hg+qyp8Dcc;~Q<oQa9sSVL?QOPA)-4m8}rH)NpFN<c8nb^wk~VGR)_ST<9SFx4y@e(u9QOX*AmkA0W1QAqm)WC?-LMfj&p`h30L7L0s>JfwJ1tu}P5VPT1QSMfDWf_o`)gq*7EWyyA`f^l%FwsPSR?In%Jn6`3RceP>WI6W=bt~e}DziGdBsT~q68V0!Uj)bpL^ku2`rb5<L50Ahr{jV*v>hUQ)LnZ&p=<jOi?_d1+zx>NT`S+iqzez{2wHf<C&QH6}mwdvo<QaM`wqF<gd;Dg)&WG8a1BYz%;yf69pe<PB*BGQ=pYxT}=5{5a3Ygn7c3vQZc0iWpZ{{A7Ayoph)LVv4#c&j43thmBs=Aal+JN7vqK-;MXc5I)cLouH>B-A3csuUVllwM8s$eG=c^CW$#jvVzQo&`}ND)F*&GW9OV!ghKx~_XM70axQP*=<Ts^qjXw_*MT?Z3C6b#L;980UU#>S^oEMikFm0K>yZkScOtsXA>KdC<2n3v1gr-+)1Xb^rl(gH^>K^CtJ{)mPF4NQCZtyincNo2_h}$P9$_xmiir{mL#4)|-u8D_#P2ys^$BQ%FqmzgmkV+NAFnC%2MO;scMmPvA1D6WnL1zTycsx&*od(kIsA0}#}0kPs<iehR}=@7HD)-{2b5Yk3QbMf&U|m|ymnD|^Zr(KH`vG}#v{HS^wYr(A+4ck?>Nqf9IFCDx7$ChT^33b{z_cU4v+qA~sT9tGOjaL-u!vFrDN2AgMjPdI@0#umWAww`c@Z9TJ}fjLjPWC@@fteMRe>LkBdbG?t%KFZlr)Y@1z)s-?L?X4f=!INOBdY3h29@wPIeJWV6TYydJot9G85rL4+bSG?o?(CqChhHr1-&^-K9Ecw8c><cQdxN*KgJGH7%<Sz>EhxDmn>Sio`&fpOe(Y%xu-V=xNo34f#+u#hAQwyjKCkKw{XVPr9~4gj%(H3_#mMG+fe;~K?Q-BkHwo&8K8h>tI13r-?lTGflh_>5q7ZOO=N5cuG(gzXdpgK*VUb{>)+K1hp22nyJJ-Vl$yyE29^W@-s%M$DlfgsMx906J^NypY4_$u~1NM7FE2b#0Y!uOk{bA~#A(wscn$4|G>2Q7E>@bEk2!v%|iK0bvU~ul`kHRhQjF6b>+k$HOa~=#uBRngXrZzGDq}jdmqg9(opW}T**S4L=ZDTkoEQ{^c6Z7==`^nM5r~d%bg75gADbfa6j5;lqGQu!7v<vf3TeYy+w1w_SIk&c;7~2vXjcq^qp&xJY#MF`m#ip?J9cjQBVb#BQ3gw*{XtEX3Pf;sYS2KLrIE*6CbTkwbcl%27qAg!h;<~4n?sD@?Yd-g$)~bqmn7t_<7IhCxFti=0eaP->(eb>^V|H=%^kK@|20`$vdww}@)r^Ibm*oPhD4<|@S_e}kthW6~biFl%Ak*Hy(u)D+lhi#bcC5D>0nl5U!-{Q|6C>}{zW1x|hBey|X7ph}h4s#$4u1=<xGWRT*1P*2*Z}DRerg}auXbm}4dfk2LFu6xE$m^fg}_!}1`~PSzU_lx8P?#v6w89sTQG?TxB_Hd`xYQ5y$qxBIuH5##hnxFlHLp9HNf~G-y7_CAzh6ykoeEFpQu=34+>S_x0j!?tZTTk$ZXnfl$ESK9Q#t<u$DB5Bk8TPaaraab>&kn3ze4gt}}bhMmO?7cKh5fN8Tc1M<qMg78uqMkh3?u`}KQrR!s6?>lV)Cipg&hRC5;!DK_?{hV^b_g^4B{fjncs?DMT3pI3m;ctu%yzpq5<;^}0dZO<SMc%z`i4eS1V&0v$5rabr8YbiOWX?fcwFM$!{VM+8ov#n$&F|6+%vwT==H|PI*CnzbX&Xu)xt7;02>X+@T_oI?DxqQKo_q?LJPX4prK|~4|hrjGGW$NvmaFKK~>)hEmWzrkI!JmiY)#~m&{<@B_@G=h9vmWWmUy{wdcGtM^^~xq2L#xB=P?9n03(ac$=&<YGxQ^%D)$d-4A(wI1^7T|Izo{0vp)^o$v2TD?W1J+|ggU-nq4_H~nEi)+i0&h;r8F)H%8d#MLG+zsVwtGD1Zx$xLSroWzQmlerfCk}{9t9}$bKqzS9gwW;jv+H8`~}{q<bhB!63re`ng-G3Liqq!KdEP7YTNb)kWx@5yvp6yAM^^)%O-W|F?zn5ZG#hq4G}H)lT=4A9cJ!M8R+|jUAZwJ$g6pFqXVXKvsl%k30l*XP1#=BgT_uO)R5B<UO_zh%ly;v0!QEV|P79<3m0~3A|w?*(mp=aI#r@SvDBm<^-E48a;b%$EIaI(xzmnWf@J$Yj?3V{LX<OOWm3?z0VCDL15l|7#h(sc46J#7q2QDNzSDWL{{GZ7R+fQU~Mc}(g1InN&x*f1sUtH*M>gWUS?wJcVh&?f|2o$5q6L5Z6)>rykC{I5c}^3D|PK1#63kw$c<aH*Qp@iX8JVcdfX&fNVX1|+NiPDsL#`*qnkxS#&>iQAgrM^vL0f)wqu%_u?#o%Jdgm&%O(mcWc#?JtH1Z?>3EaHz+7y`vc0Fwf??x9YGtoYD28DqOrzEvu*qcOGFGF5y~%9xWA|<&D@O2mBY=MJU+_$Ztu*%0=!!!a_Zzp;MsqPFXLE~iqP*g1wIS?yw!bTR+MVx9gjkHj8~;-}gqdXTzZqv1?CsQGVRc*cjkLX|(jTLLDp_@+YzOZvXQ{}Zu-4@JXey{ioYoZ_mcbXhuYGQ4-W^?HTP0uTttp_FT(jWlQ2;m1?i+@RbO#M#L-^i%ngWx_-|to9w?mo9SdOuag##oRbobZTbI$I+rnbxB?yaN{FeThYLdK2`MvTT{O@)H1wLoYzcK4;G1%q*h3BG}Y*_d^k8p^-o@7CR<&QtXU3+cWcJSKVY>~LWmy)186aVPeUb*U()sK`oADS&#o)vNbPM9`m7uJxF0a*HaggpJk=dGS6e;DP<4IcJfCaeuP4mx?54vzxglkUa!mcYwE0$<K$j+zd;r+Nc)`yncm$Fk&qHN?Aozh!K@;M8zIqc}QGP5>=ptB`Z;lOIQ>WmC;0XH*uj(SlSa71BK;7QN2-Ep!CZ*u3t5mNGJ2=694o+{N;cDH^2C^fBI!Ek*RGFBRo4I`9&^quz8G_9d{RyUso=1{zh_%U)fh**@>U;-Eg;u`XSUPp$-bQR;cG9#TaYSNcV=?I#BQ7c@Uo<(UB9LQQ@f;o`d1Z86CCZ*&Ltd@%bNG43UiyStX$z6IwozsTA5)kuerpZ=t;x8;Frb8JVDw%^F&{p<NtW(xL55=1is4k`;VmPm3xGfgxl1#lg4Z(l3JUOY}$%(yEM}(YOMR)03Wd_y`1Bl?+?f%C)l#z#f43jxm9<mDu(<kjHE`f~^~r;<Q5N{_0htOIg1>9P)c=%VX5C<mpwOHa+GzF($C5ycp%&i>6b&F(rGe2J$8CWl+5l1<=GvOS3Km3U~G=Rel;Na}#8Nxe3U<oTB9R-D?)p`dF(z%;#R@h|WxF)i=&6CqA!O*S|8A$M;THWLDnh0u+O_OhToHFxZuui#z3P^SLz$lU6R+3#T$}aPLig<_1ZSOa8tFv(;0&$c!GgfZ10n%UIY4De?Ei5|Ms;Ha-XM2rX#w`$6<X6{5qKM#<(U1c>Q0CWLnOozRfS1WomTmB80~hf>t@o27Sm6BDLzZ*9tM)KfuN2|d5B*G?K02VlRNg}hf=3$pdZb-7s_l{JEB`YWhYPm7r3Wl}|!>p)+y)9<}`T|E?L%G!Ds)#lW0oZKWZ6(j~arrDK*=OAh2jhjJxB+cN=M#fJxwoaZ8h;#&#RkA=bKWop6Eu9bKXBF$Dnhqq!N>8D%RsURvpB8u@vGnsGt=3c;%0YMVez%2X1p9YybX~Rd5#Z0({r3@8l&_Y&SMkt-Wu1~WX<qZfrK|%NOkGvUR>Fz1HHe<uU}676Yah$QTIeq0#)YAkWL%N7^?ZoMZgk^7(c1kTizt6$60H}~e+!DCLXb^bveTYoy$ldoK6WU(TAYVkbT;&Q&5B2`&GVh9cJ~)yk3zM9zU9VYQ7zi4zTGe!9Ih+kO)BQQG*>^dF1D7sxuw;Q%k&T$a(}NEvuETNtDRDUMx4^U5UIWO-pl%tuvkUrCi37{Yc6)~+!igd6DAPrJb5?l>(zc3D;_hlaq=qbPnIhCda&{iTT`=krI^6y5JHW+npZn!38|Cs9oRNU&g(MB5-WhkjY2xwYR@D!%gppO82~cYPKATqug}S<JFzD)Cw5<(U71BIvW!$8?!kNx&x#RmBTPIFeaN!bYKs*c<#6#_<A7McL+eB4G8@s`ad|8jO2~0JPSS9JjbM`-d#b~^)1U4?i@b-?4ckdLcH{#RS#W16iPMoR6V;}$9<n))pb(W=#bz`uSA-(EB*vCeeCw5>!;lu@uqD+5v0}*B)_*yiOwiFEZZUH@f@%+ST9v>@G#n5FO=LeWHYvM>4EZ*_3n+7BStD4PWKS!C0U)ZZDc@o<!c79f9#_i*vVqC_)a=FC`eHL|Jgx}~8)s}mcb!9q%_^e8WDB}XsqN1GT(+Bta@c}yB~RF9bEU(Q*h~N{zvvT(HKs-?SzH~gySw)$i<bsCN5kr;13_mQ<Gls8lK2)`B6{a=oG<~<hNg~4N-K6qRzjN+&Zpl?F}%+r3`TSr&0v~j9Xy>mjG1Efa_BWyaG_U+>igQK)(Vbmc3oS>88L0M*2{uIoZcN!nNHt=$0|7&8=U7e;syg)sHG`qM9_33Tl;PSVt4jc0Xop7mQhi$4aHVEth27ZY;#w;kYorD?6D#Wmg&?KuY}e*{X*=70|HP>ifnGp6qVp;WIL@cIK4U8OVw0cJ)|6|o6ALFUKMe(dz9<?wGNxBxxb5vwp|Ft{<_I7rI7BZUaZOr4;B5vvdpGe+iBc{V=()Oby{aY*Dt?^YQ~@>P4Tev*!YCdf&x`~y~s%IQsRojQnf09^+NcaVmTWDSY$s1dDWIKX_-}0`B;F9je<|vez7<f1nX9%4nHqX$Cp<$`U+CHMdZnk#a2Zx{d`agKv}C2m=2DONWw7FO)%Sn%`nxktu{AS)$cBk$B*hMTZB*>du<|1)kAJrdqYy%s?i!NX>4<}XP=jo2C$nVVnk<Wa@&8%jjA}SSsPTSbn%p6Wm`D~w(_moVkNKXk!K%&ug-qS1R_nEtfDhPKNW7%lJkq9QT69w$6eE5n(@W1A@}#GaQPzFpc%Ia+nl}~xtKPb<+SI(=eBje`ri7l`a-i&y4d5`62KlR323-T++oZ7wC!Wj-1P+4?%(|W{pu+kh^HebE84CvNWg%eX|(&^ENWA`Q*!*cgO!HvG3T9-Nj^e7)U@<GypCs_r?p<B?0PxQQyH9)mW-N-!1B3k3d<th2BOx#agtT5ot6&Qaey9I+J>D=E^3BdEYFDY+&zX7UDaxZp<BC0Q|E><Mz{A!ry`DP+x*%kge6YA-28FdDOa1z26RQ2F~B0fuZA@$SW8AYG06$0Caius@D@vgmi_%kI+q&OT$eHE^HkGFQXr7ewAla4Z~mMvvxHS%0gpK~lbtq)O&Sjau2Q8(S8rEZ`>yRYTtd9N-H`VrlyctzGjLr<#8Qh&{$N~Ln4~^Z!;57oCP?RZ?_4uazY#WJwLgb9bh^-3L=#B6diwqL50CVSERD3Xw#gWj*R7YaL(aq8xLCw>zeH*3W>YK)MY{NX=Au-(+scGG(0-ZA=zeAv+X_sGaijCFhNOv>_fY(@EzV!nNGEK)6F2J#+xvtKfx;F-Vbh_oO;Om`DC~q3wN46~Ersow!iG*^3#h1RRM=)JZcG)nvWlBuMeVY}23uiEuCR$$*!C;x6BafW3tN$e&CB9$XHk2!u%TMefi3FT7Pfc`o5F={<f6uNQK!1NwO!Z@FKC_@HrtEa^Mwulq7Hyj$H1t?VAzx}Y-1QUJ`7tWhRqejc8p;I$GGKV&?7QzDjBz-j2c%)oi5|nm{Bv$sQYHzt~2WI88!qBI*5iXN5dwiVO!Iv5o*{vHEy;Vwr7nSx<)Nv!=|xeo7u22ZQRN>YJMBG%l!g~^FloR?jQdjzY%t-'
# This source is embedded into homepage_gee.py in the reviewed Worker extension.
BOUNDARY_REVISION='datav-canonical-20261202-v1'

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
    import base64,zlib,requests
    from fastapi import HTTPException
    code=canonical_code(city_name,district)
    # Fixed public city geometry travels with the extension so the first Hefei
    # query is not held behind another cross-border boundary download.
    if code=='340100':
        feature=json.loads(zlib.decompress(base64.b85decode(CANONICAL_HEFEI27)))
    elif code.endswith('0000'):
        file=Path(__file__).resolve().parent/'home_national_boundaries.json'
        if not file.is_file():file=Path(__file__).resolve().parent/'static/geo/100000.json'
        features=json.loads(file.read_text(encoding='utf-8'))['features']
        feature=next((f for f in features if str(f['properties'].get('adcode'))==code),None)
        if feature is None:raise HTTPException(422,'该地区暂缺规范边界。')
    else:
        root=Path(os.getenv('MELON_HOME_CACHE_DIR','/tmp/melon-home-cache'))/'canonical-boundaries'
        root.mkdir(parents=True,exist_ok=True);path=root/(code+'.json')
        feature=None
        try:
            doc=json.loads(path.read_text(encoding='utf-8'))
            if doc['expires']>time.time():feature=doc['feature']
        except (OSError,ValueError,KeyError):pass
        if feature is None:
            response=requests.get('https://geo.datav.aliyun.com/areas_v3/bound/'+code+'.json',timeout=(3,8))
            response.raise_for_status();data=response.json()
            features=data.get('features',[]) if data.get('type')=='FeatureCollection' else [data]
            feature=next((f for f in features if str(f.get('properties',{}).get('adcode'))==code),None)
            if feature is None:raise HTTPException(422,'行政边界与地区代码不一致。')
            temp=path.with_suffix('.'+os.urandom(5).hex()+'.tmp')
            temp.write_text(json.dumps({'expires':time.time()+90*86400,'feature':feature}),encoding='utf-8');os.replace(temp,path)
    if feature.get('geometry',{}).get('type') not in ('Polygon','MultiPolygon'):raise HTTPException(422,'行政边界几何格式无效。')
    digest=hashlib.sha256(json.dumps(feature['geometry'],sort_keys=True).encode()).hexdigest()
    feature={**feature,'properties':{**feature['properties'],'boundary_revision':BOUNDARY_REVISION,'geometry_sha256':digest}}
    return feature,'DataV/'+code+'.json'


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
    import base64,zlib,requests
    if code=='340100':return json.loads(zlib.decompress(base64.b85decode(CANONICAL_HEFEI_CHILDREN27)))['features']
    # DataV has province/city children; district-level queries have no lower
    # administrative layer here and must not invent subdistrict statistics.
    if not code.endswith('00'):return []
    path=Path(os.getenv('MELON_HOME_CACHE_DIR','/tmp/melon-home-cache'))/('children-'+code+'.json')
    try:return json.loads(path.read_text(encoding='utf-8'))['features']
    except (OSError,ValueError,KeyError):pass
    response=requests.get('https://geo.datav.aliyun.com/areas_v3/bound/'+code+'_full.json',timeout=(3,8));response.raise_for_status()
    data=response.json()
    features=data.get('features',[])
    if any(f.get('geometry',{}).get('type') not in ('Polygon','MultiPolygon') for f in features):return []
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix('.'+os.urandom(5).hex()+'.tmp');temp.write_text(json.dumps(data),encoding='utf-8');os.replace(temp,path)
    return features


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
