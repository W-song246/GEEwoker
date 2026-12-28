"""Daily native-grid MODIS numbers; omit composite rendering and image sampling."""
import hashlib,json
from fastapi import HTTPException
import ee
import temperature_explorer_api as temperature
import city_boundary_api as city
from homepage_gee import BOUNDARY_REVISION

REVISION='native-daily-observations-v1'

def observations(query):
    city.validate_period(query)
    if query.metric!='temperature':
        raise HTTPException(422,'逐日预测取数接口仅支持白天地表温度。')
    feature,filename=city.city_boundary(query.city,query.district)
    area=ee.Geometry(feature['geometry'])
    projection=ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
    collection=city.images(query.start,query.end,area)
    def attach(image):
        return image.set('forecast_daily46',temperature.native_reduce(image,area,projection)
                         .set('date',image.date().format('YYYY-MM-dd')))
    raw=ee.Dictionary({
        'total':temperature.native_reduce(ee.Image.constant(1).rename('LST_C'),area,projection),
        'daily':collection.map(attach).aggregate_array('forecast_daily46'),
        'image_count':collection.size(),
    }).getInfo()
    total=int((raw.get('total') or {}).get('LST_C_count') or 0)
    geometry_sha=hashlib.sha256(json.dumps(feature['geometry'],sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()
    return {**temperature.metadata(query,'observations'),
            'source_mode':'live','boundary_revision':BOUNDARY_REVISION,
            'boundary_code':str(feature['properties']['adcode']),
            'boundary_geometry_sha256':geometry_sha,'boundary_file':filename,
            'daily':city.daily_rows(query,raw.get('daily') or [],total),'total':total,
            'image_count':int(raw.get('image_count') or 0),
            'observations_revision':REVISION,
            'statistic':'Exact same native daily mean/min/max/count and QC as region; image rendering omitted'}

"""Real observation aggregation contract; never imputes missing temperatures."""
import math

def paired_rows49(urban,rural,min_pixels=5,min_coverage=20):
    if [r['date'] for r in urban]!=[r['date'] for r in rural]:raise ValueError('城区与郊区日期不一致。')
    rows=[]
    for u,r in zip(urban,rural):
        valid=all(isinstance(x.get('mean'),(int,float)) and math.isfinite(x['mean']) and x.get('count',0)>=min_pixels and x.get('coverage',0)>=min_coverage for x in (u,r))
        rows.append({'date':u['date'],'urban_c':u.get('mean'),'rural_c':r.get('mean'),'uhi_c':u['mean']-r['mean'] if valid else None,'urban_count':u['count'],'rural_count':r['count'],'urban_coverage':u['coverage'],'rural_coverage':r['coverage'],'paired_valid':valid})
    good=[r for r in rows if r['paired_valid']]
    avg=lambda key:sum(r[key] for r in good)/len(good) if good else None
    summary={'urban_c':avg('urban_c'),'rural_c':avg('rural_c'),'uhi_c':avg('uhi_c'),'valid_days':len(good),'total_days':len(rows),'urban_coverage':sum(r['urban_coverage'] for r in rows)/len(rows) if rows else 0,'rural_coverage':sum(r['rural_coverage'] for r in rows)/len(rows) if rows else 0}
    return rows,summary

"""GHSL urban centre versus equal-area eligible rural reference; native MODIS."""
import copy,math,os,threading,time
from pathlib import Path
from datetime import timedelta

HEAT_REVISION49='ghsl-centre-rural-equal-area-terrain-native-v3'
HEAT_SMOD49='JRC/GHSL/P2023A/GHS_SMOD_V2-0'
_heat_geometries49={};_heat_geometry_lock49=threading.RLock()

from shapely.geometry import shape as _shape63,mapping as _mapping63
from shapely import make_valid as _valid63

_heat_geometry_locks46 = [threading.RLock() for _ in range(32)]

def _geometry_info63(value, stage, timings=None):
    began=time.monotonic()
    try:
        return value.getInfo()
    except Exception as error:
        reason = '卫星计算内存上限' if 'memory limit' in str(error).lower() else '卫星计算内部暂时错误' if 'internal error' in str(error).lower() else '卫星计算暂未完成'
        raise HTTPException(422, '城郊边界' + stage + '：' + reason + '，可稍后重试。') from error
    finally:
        if timings is not None:timings.append({'stage':stage,'seconds':round(time.monotonic()-began,3)})

def _heat_geometry49(query, feature):
    began=time.monotonic();timings=[]
    def measured(saved,cache):
        result=copy.deepcopy(saved)
        result['performance46']={'geometry_pipeline':'rural-union-local49-v1','geometry_cache':cache,'geometry_seconds':round(time.monotonic()-began,3),'gee_calls':sum(row.get('remote',True) for row in timings),'stages':list(timings)}
        return result
    epoch = min(2020, max(1975, query.start.year // 5 * 5))
    code = str(feature['properties']['adcode'])
    if code.endswith('0000') and code not in ('110000', '120000', '310000', '500000'):
        raise HTTPException(422, '省级范围请先选择研究城市；省内各城市不能合并为一个城区。')
    key = hashlib.sha256(json.dumps([HEAT_REVISION49, code, epoch, feature['geometry']], sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    path = Path(os.getenv('MELON_QUERY_CACHE_DIR', '/tmp/melon-query-cache')) / ('heat-geometry49-' + key + '.json')
    with _heat_geometry_locks46[int(key[:8],16)%len(_heat_geometry_locks46)]:
        if key in _heat_geometries49:
            return measured(_heat_geometries49[key],'memory')
        try:
            saved = json.loads(path.read_text(encoding='utf-8'))
            if saved.get('revision') == HEAT_REVISION49:
                _heat_geometries49[key] = saved
                return measured(saved,'disk')
        except (OSError, ValueError):
            pass
        scope = ee.Geometry(feature['geometry'])
        smod = ee.Image(HEAT_SMOD49 + '/' + str(epoch)).select('smod_code')
        proj = smod.projection()

        def vectors(mask, area):
            return mask.selfMask().toInt().reduceToVectors(reducer=ee.Reducer.countEvery(), geometry=area, crs=proj, geometryType='polygon', geometryInNativeProjection=True, eightConnected=True, bestEffort=False, maxPixels=20000000.0, tileScale=16)
        centres = vectors(smod.eq(30), scope).map(lambda f: f.set('area49', f.geometry().area(30))).sort('area49', False)
        selected=ee.Feature(centres.first())
        first = _geometry_info63(ee.Algorithms.If(centres.size().gt(0),ee.Dictionary({'feature':selected,'longitude':selected.geometry().centroid(1).transform('EPSG:4326',1).coordinates().get(0)}),None), '识别城区及位置',timings)
        if first is None:
            raise HTTPException(422, '所选范围没有GHSL城市中心区，保留温度与植被结果；可选择所属城市查看城郊温差。')

        def points(v):
            if isinstance(v, list) and len(v) >= 2 and isinstance(v[0], (int, float)):
                yield v
            elif isinstance(v, list):
                for item in v:
                    yield from points(item)
        longitudes = [first['longitude']]
        zone = max(1, min(60, int(((min(longitudes) + max(longitudes)) / 2 + 180) // 6) + 1))
        local = ee.Projection('EPSG:' + str(32600 + zone))
        dem = ee.Image('USGS/SRTMGL1_003').select('elevation')
        elevation = dem.reduceResolution(reducer=ee.Reducer.mean(), maxPixels=4096)
        slope = ee.Terrain.slope(dem).reduceResolution(reducer=ee.Reducer.mean(), maxPixels=4096)
        core_expr=ee.Geometry(first['feature']['geometry']).transform(local,1)
        metadata=_geometry_info63(ee.Dictionary({'core':core_expr,'area':core_expr.area(1,local),'elevation':elevation.reduceRegion(reducer=ee.Reducer.mean(),geometry=core_expr,crs=proj,maxPixels=20000000.0,tileScale=16).get('elevation')}),'城区投影面积及地形',timings)
        core=ee.Geometry(metadata['core']);target=metadata['area'];core_elevation=ee.Number(metadata['elevation'])
        eligible = smod.gte(11).And(smod.lte(13)).And(elevation.subtract(core_elevation).abs().lte(100)).And(slope.lte(5))
        rural_data = _geometry_info63(vectors(eligible, core.buffer(50000, ee.ErrorMargin(1, 'projected'), local)).map(lambda f: f.setGeometry(f.geometry().transform(local, 1))), '筛选乡村地形',timings)
        local_began46=time.monotonic()
        core_shape = _valid63(_shape63(metadata['core']))
        from shapely.ops import unary_union
        rural_shape = _valid63(unary_union([_valid63(_shape63(f['geometry'])) for f in rural_data['features']])).difference(core_shape)
        if abs(core_shape.area - target) / max(target, 1) > 0.0001:
            raise HTTPException(422, '城区投影面积校验未通过，停止城郊计算。')
        low = 0.0
        high = 50000.0
        for _ in range(15):
            middle = (low + high) / 2
            candidate = core_shape.buffer(middle, quad_segs=128).difference(core_shape).intersection(rural_shape)
            a = candidate.area
            if a >= target:
                high = middle
            else:
                low = middle
        selected = core_shape.buffer(high, quad_segs=128).difference(core_shape).intersection(rural_shape)
        rural = ee.Geometry(_mapping63(selected), proj=local, geodesic=False)
        timings.append({'stage':'本地等面积选区','seconds':round(time.monotonic()-local_began46,3),'remote':False})
        raw = _geometry_info63(ee.Dictionary({'urban': core.transform('EPSG:4326', 1), 'rural': rural.transform('EPSG:4326', 1), 'urban_area_m2': target, 'rural_area_m2': selected.area, 'maximum_rural_area_m2': rural_shape.area, 'radius_m': high, 'urban_elevation_m': core_elevation, 'rural_elevation_m': elevation.reduceRegion(reducer=ee.Reducer.mean(), geometry=rural, crs=proj, maxPixels=20000000.0, tileScale=16).get('elevation'), 'overlap_m2': core_shape.intersection(selected).area}), '最终面积复核',timings)
        if raw['urban_area_m2'] < 4000000.0:
            raise HTTPException(422, '城市中心区面积不足4平方公里，当前1公里温度产品不适合计算该范围的城郊温差。')
        ratio = raw['rural_area_m2'] / raw['urban_area_m2']
        if abs(ratio - 1) > 0.02 or raw['overlap_m2'] > max(100, raw['urban_area_m2'] * 0.0001):
            raise HTTPException(422, '城郊划分校验未通过：面积比 ' + str(round(ratio, 5)) + '，交叠 ' + str(round(raw['overlap_m2'])) + '平方米；50公里内可用乡村 ' + str(round(raw['maximum_rural_area_m2'] / 1000000.0, 2)) + '平方公里。')
        if len(json.dumps(raw)) > 2000000:
            raise HTTPException(422, '城郊边界过于复杂，当前计算未通过边界大小检查。')
        saved = {**raw, 'revision': HEAT_REVISION49, 'epoch': epoch, 'boundary_code': code, 'area_ratio': ratio, 'geometry_key': key}
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix('.tmp')
        temporary.write_text(json.dumps(saved, allow_nan=False), encoding='utf-8')
        os.replace(temporary, path)
        _heat_geometries49[key] = saved
        return measured(saved,'miss')

def heat_island49(query,download_map):
    city.validate_period(query)
    if query.metric!='temperature':raise HTTPException(422,'城郊温差随温度查询计算。')
    feature,filename=city.city_boundary(query.city,query.district)
    geo=_heat_geometry49(query,feature);urban=ee.Geometry(geo['urban']);rural=ee.Geometry(geo['rural']);extent=urban.union(rural,30)
    projection=ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
    def read_period(night):
        def prepare(image):
            qa=image.select('QC_Night' if night else 'QC_Day');good=qa.bitwiseAnd(3).eq(0).And(qa.rightShift(6).bitwiseAnd(3).lte(1))
            return image.select('LST_Night_1km' if night else 'LST_Day_1km').multiply(.02).subtract(273.15).rename('LST_C').updateMask(good).copyProperties(image,['system:time_start'])
        collection=ee.ImageCollection(city.DATASET).filterDate(query.start.isoformat(),(query.end+timedelta(days=1)).isoformat()).filterBounds(extent).map(prepare).sort('system:time_start')
        def attach(image):
            d=image.date().format('YYYY-MM-dd')
            return image.set('heat_urban49',temperature.native_reduce(image,urban,projection).set('date',d)).set('heat_rural49',temperature.native_reduce(image,rural,projection).set('date',d))
        attached=collection.map(attach)
        raw=ee.Dictionary({'urban_total':temperature.native_reduce(ee.Image.constant(1).rename('LST_C'),urban,projection),'rural_total':temperature.native_reduce(ee.Image.constant(1).rename('LST_C'),rural,projection),'urban':attached.aggregate_array('heat_urban49'),'rural':attached.aggregate_array('heat_rural49')}).getInfo()
        ut=int(raw['urban_total'].get('LST_C_count') or 0);rt=int(raw['rural_total'].get('LST_C_count') or 0)
        if min(ut,rt)<5:raise HTTPException(422,'城郊至少一侧不足5个原生温度像元，保留原区域结果。')
        rows,summary=paired_rows49(city.daily_rows(query,raw['urban'],ut),city.daily_rows(query,raw['rural'],rt))
        return collection,rows,{**summary,'urban_total_pixels':ut,'rural_total_pixels':rt}
    collection,rows,summary=read_period(False);_,night_rows,night_summary=read_period(True)
    valid=[r for r in rows if r['paired_valid']];png=None;bounds=city.raster_bounds(extent)
    if valid:
        means=ee.Dictionary({r['date']:r['rural_c'] for r in valid});dates=[r['date'] for r in valid]
        ready=collection.map(lambda im:im.set('heat_date49',im.date().format('YYYY-MM-dd'))).filter(ee.Filter.inList('heat_date49',dates))
        def anomaly(im):return im.subtract(ee.Image.constant(ee.Number(means.get(im.date().format('YYYY-MM-dd'))))).rename('LST_C').toFloat()
        image=ready.map(anomaly).mean().setDefaultProjection(projection)
        png=download_map(image,extent,palette=['2455a4','55b8dc','f7f7e9','ffb256','c32d35'],minimum=-8,maximum=8,white_background=False)
    provenance={'urban_dataset':HEAT_SMOD49,'urban_epoch':geo['epoch'],'urban_class':30,'urban_rule':'所选行政范围内面积最大的GHSL城市中心区斑块','reference_classes':[11,12,13],'reference_rule':'外部同海拔平缓乡村参考区，与城市中心区等面积','terrain_dataset':'USGS/SRTMGL1_003','maximum_elevation_difference_m':100,'maximum_slope_degrees':5,'maximum_radius_m':50000,'area_tolerance':.02,'thermal_dataset':city.DATASET,'native_thermal_grid':True,'quality':'QC mandatory=0; LST error<=2K','minimum_pixels':5,'minimum_coverage_percent':20,'aggregation':'仅两区同时有效日期的每日温差再取平均','formula':'SUHI = mean(T_urban(day) - T_rural(day))','sources':[{'title':'GHSL城市化分类与年份','url':'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_SMOD_V2-0'},{'title':'MODIS地表温度及质量控制','url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD11A1'},{'title':'SRTM高程数据','url':'https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003'}]}
    return {**temperature.metadata(query,'heat_island'),'source_mode':'live','boundary_revision':BOUNDARY_REVISION,'statistic':'Mean of jointly QC-valid daily urban-minus-rural temperature differences','boundary_geometry_sha256':hashlib.sha256(json.dumps(feature['geometry'],sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest(),'boundary_code':geo['boundary_code'],'boundary_file':filename,'method_revision':HEAT_REVISION49,'status':'ready','summary':summary,'daily':rows,'night_summary':night_summary,'night_daily':night_rows,'urban_feature':{'type':'Feature','properties':{'name':'城区 · GHSL城市中心区','role':'urban'},'geometry':geo['urban']},'rural_feature':{'type':'Feature','properties':{'name':'郊区 · 等面积参考区','role':'rural'},'geometry':geo['rural']},'geometry':{k:geo[k] for k in ('urban_area_m2','rural_area_m2','radius_m','area_ratio','urban_elevation_m','rural_elevation_m','overlap_m2','epoch','geometry_key')},'bounds':bounds,'map_png_base64':png,'map_scale':{'minimum':-8,'maximum':8,'unit':'°C','name':'像元温度减当日郊区均温，再对有效日期平均'},'provenance':provenance}

"""Statistics first: both zones and both day/night bands on the native grid."""
import copy,hashlib,json,math,os,time
from pathlib import Path
from datetime import timedelta

FAST_HEAT50 = 'native-two-zone-two-band-v4-reviewed-fallback'
HEAT_QUALITY_TEXT40 = 'QC mandatory=0优先；仅原城郊配对失败时，接受mandatory=1且数据质量=0、发射率误差≤0.02、LST误差等级≤2K的实际反演；两区均≥5像元、覆盖率≥20%。'
RING_HEAT50=HEAT_REVISION49+'|equal-area-ring-v1'

def _heat_geometry50(query,feature):
    base=_heat_geometry49(query,feature)
    if getattr(query,'reference','matched')!='ring':return base
    key=hashlib.sha256(json.dumps([RING_HEAT50,base['geometry_key']],sort_keys=True).encode()).hexdigest()
    path=Path(os.getenv('MELON_QUERY_CACHE_DIR','/tmp/melon-query-cache'))/('heat-ring50-'+key+'.json')
    try:return json.loads(path.read_text(encoding='utf-8'))
    except (OSError,ValueError):pass
    coordinates=ee.Geometry(base['urban']).centroid(1).coordinates().getInfo();zone=max(1,min(60,int((coordinates[0]+180)//6)+1));local=ee.Projection('EPSG:'+str(32600+zone))
    core=ee.Geometry(base['urban']).transform(local,1);target=core.area(1,local);low=ee.Number(0);high=ee.Number(50000)
    for _ in range(15):
        middle=low.add(high).divide(2);a=core.buffer(middle,ee.ErrorMargin(1,'projected'),local).difference(core,1,local).area(1,local);reaches=a.gte(target)
        high=ee.Number(ee.Algorithms.If(reaches,middle,high));low=ee.Number(ee.Algorithms.If(reaches,low,middle))
    rural=core.buffer(high,ee.ErrorMargin(1,'projected'),local).difference(core,1,local)
    raw=ee.Dictionary({'rural':rural.transform('EPSG:4326',1),'rural_area_m2':rural.area(1,local),'overlap_m2':core.intersection(rural,1,local).area(1,local),'radius_m':high}).getInfo()
    result={**base,**raw,'revision':RING_HEAT50,'geometry_key':key,'rural_elevation_m':None,'area_ratio':raw['rural_area_m2']/base['urban_area_m2']}
    if abs(result['area_ratio']-1)>.02:raise HTTPException(422,'等面积环带校验未通过。')
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(result,allow_nan=False),encoding='utf-8');os.replace(tmp,path);return result

def _heat_query50(query):
    return query.model_dump(mode='json') if hasattr(query,'model_dump') else json.loads(query.json())

def _heat_bounds50(geo):
    points=[]
    def visit(v):
        if isinstance(v,list) and len(v)>=2 and all(isinstance(a,(int,float)) for a in v[:2]):points.append(v[:2])
        elif isinstance(v,list):
            for x in v:visit(x)
    visit(geo['urban']['coordinates']);visit(geo['rural']['coordinates'])
    if not points:raise ValueError('城郊边界为空。')
    return [[min(p[1] for p in points),min(p[0] for p in points)],[max(p[1] for p in points),max(p[0] for p in points)]]

def _heat_envelope50(query,operation):
    city.validate_period(query)
    if query.metric!='temperature':raise HTTPException(422,'城郊热岛计算使用地表温度。')
    feature,filename=city.city_boundary(query.city,query.district)
    geo=_heat_geometry50(query,feature)
    return {**temperature.metadata(query,operation),'source_mode':'live','boundary_revision':BOUNDARY_REVISION,
            'boundary_code':str(feature['properties']['adcode']),'boundary_file':filename,
            'boundary_geometry_sha256':hashlib.sha256(json.dumps(feature['geometry'],sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest(),
            'method_revision':geo['revision'],'reference_mode':getattr(query,'reference','matched'),'reference':geo,'bounds':_heat_bounds50(geo),
            'urban_feature':{'type':'Feature','properties':{'name':'城区 · GHSL城市中心区','role':'urban'},'geometry':geo['urban']},
            'rural_feature':{'type':'Feature','properties':{'name':'郊区 · 等面积外环带' if getattr(query,'reference','matched')=='ring' else '郊区 · 等面积乡村参考区','role':'rural'},'geometry':geo['rural']},
            'geometry':{k:geo[k] for k in ('urban_area_m2','rural_area_m2','radius_m','area_ratio','urban_elevation_m','rural_elevation_m','overlap_m2','epoch','geometry_key')}}

def heat50_geometry(query):
    began=time.monotonic();d=_heat_envelope50(query,'heat50_geometry');d.update(status='ready',elapsed_seconds=round(time.monotonic()-began,3));return d

def heat50_restore_reference(query,reference):
    """Only called by the authenticated platform, using an archived GEE result."""
    feature,_=city.city_boundary(query.city,query.district);code=str(feature['properties']['adcode']);epoch=min(2020,max(1975,(query.start.year//5)*5))
    key=hashlib.sha256(json.dumps([HEAT_REVISION49,code,epoch,feature['geometry']],sort_keys=True,separators=(',',':')).encode()).hexdigest();ring=getattr(query,'reference','matched')=='ring';revision=RING_HEAT50 if ring else HEAT_REVISION49
    if ring:key=hashlib.sha256(json.dumps([RING_HEAT50,key],sort_keys=True).encode()).hexdigest()
    if reference.get('geometry_key')!=key or reference.get('revision')!=revision or reference.get('boundary_code')!=code or reference.get('epoch')!=epoch:raise HTTPException(422,'缓存参考区与官方范围不一致。')
    if len(json.dumps(reference))>2_000_000:raise HTTPException(422,'参考区文件过大。')
    for field in ('urban_area_m2','rural_area_m2','overlap_m2','radius_m'):
        if not isinstance(reference.get(field),(int,float)) or not math.isfinite(reference[field]):raise HTTPException(422,'参考区参数无效。')
    if reference['urban_area_m2']<4e6:raise HTTPException(422,'城区面积不足。')
    ratio=reference['rural_area_m2']/reference['urban_area_m2']
    if abs(ratio-1)>.02 or reference['overlap_m2']>max(100,reference['urban_area_m2']*.0001) or not 0<reference['radius_m']<=50000:raise HTTPException(422,'参考区校验未通过。')
    _heat_bounds50(reference)
    path=Path(os.getenv('MELON_QUERY_CACHE_DIR','/tmp/melon-query-cache'))/(('heat-ring50-' if ring else 'heat-geometry49-')+key+'.json')
    with _heat_geometry_lock49:
        path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(reference,allow_nan=False),encoding='utf-8');os.replace(tmp,path);_heat_geometries49[key]=copy.deepcopy(reference)
    return {'status':'ready','reference_key':key}

def _heat_quality_masks40(image, part):
    qa = image.select('QC_' + part)
    raw = image.select('LST_' + part + '_1km')
    mandatory = qa.bitwiseAnd(3)
    error = qa.rightShift(6).bitwiseAnd(3).lte(1)
    strict = mandatory.eq(0).And(error)
    detailed = mandatory.eq(1).And(qa.rightShift(2).bitwiseAnd(3).eq(0)).And(qa.rightShift(4).bitwiseAnd(3).lte(1)).And(error).And(raw.gte(7500))
    return raw.multiply(0.02).subtract(273.15), strict, strict.Or(detailed)

def _heat_collection50(query, extent, statistics=None, quality_diagnostic=False):
    # Selection is made per period and date, never by picking pixels from a
    # different satellite or borrowing another day. All downstream products
    # obtain the identical recorded quality tier for each valid date.
    dates = {}
    for part, field in (('day', 'daily'), ('night', 'night_daily')):
        dates[part] = ee.List([r['date'] for r in (statistics or {}).get(field, []) if r.get('paired_valid') and r.get('observation_quality40') == 'detailed'])
    def prepare(image):
        bands = []
        for title in ('Day', 'Night'):
            part = title.lower()
            raw, strict, detailed = _heat_quality_masks40(image, title)
            high = raw.updateMask(strict).rename(part)
            extra = raw.updateMask(detailed).rename(part)
            if quality_diagnostic:
                bands.extend([high, extra.rename(part + '_reviewed')])
            elif statistics:
                bands.append(ee.Image(ee.Algorithms.If(dates[part].contains(image.date().format('YYYY-MM-dd')), extra, high)).rename(part))
            else:
                bands.append(high)
        return ee.Image.cat(bands).copyProperties(image, ['system:time_start'])
    return ee.ImageCollection(city.DATASET).filterDate(query.start.isoformat(), (query.end + timedelta(days=1)).isoformat()).filterBounds(extent).map(prepare).sort('system:time_start')

def merge_quality_rows40(strict_urban, strict_rural, reviewed_urban, reviewed_rural):
    strict_rows, strict_summary = paired_rows49(strict_urban, strict_rural)
    reviewed_rows, _ = paired_rows49(reviewed_urban, reviewed_rural)
    if [r['date'] for r in strict_rows] != [r['date'] for r in reviewed_rows]:
        raise ValueError('两级质量观测日历不一致。')
    chosen_u, chosen_r, tiers = [], [], []
    for i, (s, r) in enumerate(zip(strict_rows, reviewed_rows)):
        use_reviewed = not s['paired_valid'] and r['paired_valid']
        chosen_u.append(reviewed_urban[i] if use_reviewed else strict_urban[i])
        chosen_r.append(reviewed_rural[i] if use_reviewed else strict_rural[i])
        tiers.append('primary' if s['paired_valid'] else 'detailed' if use_reviewed else 'unavailable')
    rows, summary = paired_rows49(chosen_u, chosen_r)
    for row, tier in zip(rows, tiers):
        row['observation_quality40'] = tier
    summary.update(primary_valid_days=tiers.count('primary'), detailed_additional_days=tiers.count('detailed'), quality_policy=FAST_HEAT50)
    diagnostics = {'primary_valid_days': tiers.count('primary'), 'detailed_additional_days': tiers.count('detailed'), 'valid_days': summary['valid_days'], 'total_days': summary['total_days'], 'no_primary_qc_both_zones':sum(r['urban_count']==0 and r['rural_count']==0 for r in strict_rows), 'no_reviewed_qc_both_zones':sum(r['urban_count']==0 and r['rural_count']==0 for r in reviewed_rows), 'primary_mean_uhi_c':strict_summary['uhi_c']}
    return rows, summary, diagnostics

def _heat_stats_path50(query):
    raw=_heat_query50(query);raw.pop('thermal_period',None);key=hashlib.sha256(json.dumps([FAST_HEAT50,raw],sort_keys=True).encode()).hexdigest()
    return Path(os.getenv('MELON_QUERY_CACHE_DIR','/tmp/melon-query-cache'))/('heat-fast50-'+key+'.json')

def heat50_statistics(query):
    began = time.monotonic()
    d = _heat_envelope50(query, 'heat50_statistics')
    envelope_done=time.monotonic()
    geo = d['reference']
    urban = ee.Geometry(geo['urban'])
    rural = ee.Geometry(geo['rural'])
    bounds = d['bounds']
    extent = ee.Geometry.Rectangle([bounds[0][1], bounds[0][0], bounds[1][1], bounds[1][0]], geodesic=False)
    zones = ee.FeatureCollection([ee.Feature(urban, {'role': 'urban'}), ee.Feature(rural, {'role': 'rural'})])
    projection = ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
    grid = projection.getInfo()
    grid_done=time.monotonic()
    reducer = ee.Reducer.mean().combine(ee.Reducer.minMax(), sharedInputs=True).combine(ee.Reducer.count(), sharedInputs=True)

    def reduce_zones(image, reducer):
        return image.reduceRegions(collection=zones, reducer=reducer, crs=grid['crs'], crsTransform=grid['transform'], tileScale=4)

    def dictionaries(fc):
        return fc.toList(2).map(lambda f: ee.Feature(f).toDictionary())

    def attach(image):
        return image.set('stats50', ee.Dictionary({'date': image.date().format('YYYY-MM-dd'), 'zones': dictionaries(reduce_zones(image, reducer))}))
    collection = _heat_collection50(query, extent, quality_diagnostic=True)
    raw = ee.Dictionary({'source_latest_millis': collection.aggregate_max('system:time_start'), 'totals': dictionaries(reduce_zones(ee.Image.constant(1).rename('support'), reducer)), 'rows': collection.map(attach).aggregate_array('stats50')}).getInfo()
    reduction_done=time.monotonic()
    d['performance46']={'revision':'cold-query-stages46-v1','geometry':geo.get('performance46'),
        'envelope_seconds':round(envelope_done-began,3),'projection_seconds':round(grid_done-envelope_done,3),
        'native_reduction_seconds':round(reduction_done-grid_done,3),'fresh_statistics':True}
    totals = {r['role']: int(r.get('count', r.get('support_count', 0)) or 0) for r in raw['totals']}
    for row in raw['rows']:
        if any(((z.get(p + '_count') or 0) > totals[z['role']] for z in row['zones'] for p in ('day', 'night', 'day_reviewed', 'night_reviewed'))):
            raise HTTPException(422, '原生网格像元计数超过同口径分母，已停止展示。')
    if min(totals.values()) < 5:
        raise HTTPException(422, '城郊至少一侧不足5个原生温度像元。')
    quality_diagnostics = {}
    for part in ('day', 'night'):
        def rows_for_band(band):
            output = {'urban': [], 'rural': []}
            for row in raw['rows']:
                for z in row['zones']:
                    output[z['role']].append({'date': row['date'], **{'LST_C_' + stat: z.get(band + '_' + stat) for stat in ('mean', 'min', 'max', 'count')}})
            return (city.daily_rows(query, output['urban'], totals['urban']), city.daily_rows(query, output['rural'], totals['rural']))
        u, r = rows_for_band(part)
        u2, r2 = rows_for_band(part + '_reviewed')
        rows, summary, diagnostics = merge_quality_rows40(u, r, u2, r2)
        summary.update(urban_total_pixels=totals['urban'], rural_total_pixels=totals['rural'])
        quality_diagnostics[part] = diagnostics
        d['daily' if part == 'day' else 'night_daily'] = rows
        d['summary' if part == 'day' else 'night_summary'] = summary
    d.update(observation_quality_revision=FAST_HEAT50, observation_quality40=quality_diagnostics, quality=HEAT_QUALITY_TEXT40)
    from datetime import datetime, timezone
    d.update(source_latest_date=datetime.fromtimestamp(raw['source_latest_millis'] / 1000, tz=timezone.utc).date().isoformat() if raw.get('source_latest_millis') else None, status='ready', statistics_revision=FAST_HEAT50, statistic='Mean of jointly QC-valid daily urban-minus-rural differences', has_map=False, map_pending=True, elapsed_seconds=round(time.monotonic() - began, 3), provenance={'thermal_dataset': city.DATASET, 'native_thermal_grid': True, 'quality': HEAT_QUALITY_TEXT40, 'observation_quality_revision': FAST_HEAT50, 'minimum_pixels': 5, 'minimum_coverage_percent': 20, 'aggregation': '同日、共同有效观测的城区减郊区，再对有效日期平均', 'urban_dataset': HEAT_SMOD49, 'urban_epoch': geo['epoch'], 'reference_classes': [11, 12, 13], 'maximum_elevation_difference_m': 100, 'maximum_slope_degrees': 5, 'area_tolerance': 0.02, 'sources': [{'title': 'MODIS地表温度与质量控制', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD11A1'}, {'title': 'GHSL城市化分类', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_SMOD_V2-0'}]})
    if getattr(query, 'reference', 'matched') == 'ring':
        d['provenance'].update(reference_classes=None, maximum_elevation_difference_m=None, maximum_slope_degrees=None, reference_rule='城区边界外等面积几何环带，包含环带内实际地表类型')
    path = _heat_stats_path50(query)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(d, allow_nan=False), encoding='utf-8')
    os.replace(tmp, path)
    return d

def heat50_image(query, download_map):
    try:
        d = json.loads(_heat_stats_path50(query).read_text(encoding='utf-8'))
    except (OSError, ValueError):
        d = heat50_statistics(query)
    geo = d['reference']
    urban = ee.Geometry(geo['urban'])
    rural = ee.Geometry(geo['rural'])
    b = d['bounds']
    extent = ee.Geometry.Rectangle([b[0][1], b[0][0], b[1][1], b[1][0]], geodesic=False)
    part = getattr(query, 'thermal_period', 'day')
    valid = [r for r in d['night_daily' if part == 'night' else 'daily'] if r['paired_valid']]
    png = None
    stats = {}
    if valid:
        means = ee.Dictionary({r['date']: r['rural_c'] for r in valid})
        dates = [r['date'] for r in valid]
        collection = _heat_collection50(query, extent, statistics=d).map(lambda im: im.set('heat_date50', im.date().format('YYYY-MM-dd'))).filter(ee.Filter.inList('heat_date50', dates))
        image = collection.map(lambda im: im.select(part).subtract(ee.Number(means.get(im.date().format('YYYY-MM-dd')))).rename('LST_C').toFloat()).mean()
        projection = ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
        image = image.setDefaultProjection(projection)
        image = image.clipToCollection(ee.FeatureCollection([ee.Feature(urban), ee.Feature(rural)]))
        png = download_map(image, extent, palette=['2455a4', '55b8dc', 'f7f7e9', 'ffb256', 'c32d35'], minimum=-8, maximum=8, white_background=False)
        area = ee.Image.pixelArea().rename('area').updateMask(image.mask()).setDefaultProjection(projection)
        raw = ee.Dictionary({'valid_area': temperature.native_reduce(area, urban, projection, ee.Reducer.sum()), 'hot_area': temperature.native_reduce(area.updateMask(image.gt(0)), urban, projection, ee.Reducer.sum())}).getInfo()
        valid_area = raw['valid_area'].get('area')
        hot_area = raw['hot_area'].get('area') or 0
        stats = {'valid_urban_area_m2': valid_area, 'hot_urban_area_m2': hot_area, 'hot_area_fraction': hot_area / valid_area if valid_area else None, 'threshold_c': 0, 'definition': '城区有效原生网格内，逐日郊区基准温差平均值大于0℃的面积/有效观测面积；按像元与城区交集面积加权，缺测排除'}
    return {**{k: d[k] for k in ('schema', 'dataset', 'metric', 'city', 'district', 'start', 'end', 'boundary_revision', 'boundary_code', 'boundary_geometry_sha256', 'method_revision', 'bounds')}, 'operation': 'heat50_image', 'observation_quality_revision': FAST_HEAT50, 'thermal_period': part, 'source_mode': 'live', 'status': 'ready', 'map_png_base64': png, 'map_statistics': stats, 'map_scale': {'minimum': -8, 'maximum': 8, 'unit': '°C'}}

"""QC-screened surface factors aggregated onto the unchanged MODIS LST grid."""
def thermal_factors50(query):
    began=time.monotonic();d=_heat_envelope50(query,'thermal_factors50');geo=d['reference'];b=d['bounds']
    extent=ee.Geometry.Rectangle([b[0][1],b[0][0],b[1][1],b[1][0]],geodesic=False)
    zones=ee.FeatureCollection([ee.Feature(ee.Geometry(geo['urban'])),ee.Feature(ee.Geometry(geo['rural']))]);area=zones.geometry(1)
    projection=ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
    start=query.start.isoformat();end=(query.end+timedelta(days=1)).isoformat();days=(query.end-query.start).days+1
    def native(image):return image.reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
    lst=_heat_collection50(query,extent).select('day');mean=lst.mean().rename('lst_c').setDefaultProjection(projection)
    mean=mean.updateMask(lst.count().gte(max(1,math.ceil(days*.2))))
    def reflectance(im):
        qa=im.select('StateQA');bandqa=im.select('QA');good=qa.bitwiseAnd(3).eq(0).And(qa.rightShift(2).bitwiseAnd(1).eq(0)).And(qa.rightShift(8).bitwiseAnd(3).eq(0)).And(qa.rightShift(10).bitwiseAnd(1).eq(0)).And(qa.rightShift(12).bitwiseAnd(1).eq(0)).And(qa.rightShift(15).bitwiseAnd(1).eq(0)).And(bandqa.rightShift(6).bitwiseAnd(15).eq(0)).And(bandqa.rightShift(22).bitwiseAnd(15).eq(0))
        nir=im.select('sur_refl_b02').multiply(.0001);swir=im.select('sur_refl_b06').multiply(.0001);den=swir.add(nir)
        return swir.subtract(nir).divide(den).rename('ndbi').updateMask(good.And(den.abs().gt(.001))).setDefaultProjection(im.select('sur_refl_b02').projection())
    def vegetation(im):
        v=im.select('NDVI').multiply(.0001);return v.updateMask(im.select('SummaryQA').eq(0).And(v.gte(-.2)).And(v.lte(1))).rename('ndvi').setDefaultProjection(im.select('NDVI').projection())
    def albedo(im):
        v=im.select('Albedo_WSA_shortwave').multiply(.001);return v.updateMask(im.select('BRDF_Albedo_Band_Mandatory_Quality_shortwave').eq(0).And(v.gte(0)).And(v.lte(1))).rename('albedo').setDefaultProjection(im.select('Albedo_WSA_shortwave').projection())
    collections={'ndvi':ee.ImageCollection('MODIS/061/MOD13Q1').filterDate((query.start-timedelta(days=15)).isoformat(),end).filterBounds(extent).map(vegetation),
                 'ndbi':ee.ImageCollection('MODIS/061/MOD09A1').filterDate((query.start-timedelta(days=7)).isoformat(),end).filterBounds(extent).map(reflectance),
                 'albedo':ee.ImageCollection('MODIS/061/MCD43A3').filterDate(start,end).filterBounds(extent).map(albedo)}
    sizes=ee.Dictionary({k:v.size() for k,v in collections.items()}).getInfo();stack=mean;available=[]
    for name,collection in collections.items():
        if sizes[name]:
            first=ee.Image(collection.first());composite=collection.mean().setDefaultProjection(first.projection());stack=stack.addBands(native(composite));available.append(name)
    land=ee.ImageCollection('MODIS/061/MCD12Q1').filter(ee.Filter.calendarRange(2001,min(2024,query.start.year),'year')).sort('system:time_start',False).first();land=ee.Image(land);lc=land.select('LC_Type1');landyear=int(land.date().format('YYYY').getInfo())
    for name,mask in [('tree_fraction',lc.gte(1).And(lc.lte(5))),('built_fraction',lc.eq(13)),('water_fraction',lc.eq(17))]:
        stack=stack.addBands(native(mask.updateMask(lc.gte(1).And(lc.lte(17))).toFloat().rename(name)));available.append(name)
    dem=ee.Image('USGS/SRTMGL1_003').select('elevation');stack=stack.addBands(native(dem.rename('elevation_m'))).addBands(native(ee.Terrain.slope(dem).rename('slope_deg')));available+=['elevation_m','slope_deg']
    built=ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/'+str(geo['epoch'])).select('built_surface');built_fraction=built.divide(ee.Image.pixelArea()).clamp(0,1).rename('built_surface_fraction').setDefaultProjection(built.projection());stack=stack.addBands(native(built_fraction));available.append('built_surface_fraction')
    population=ee.Image('JRC/GHSL/P2023A/GHS_POP/'+str(geo['epoch'])).select('population_count');density=population.divide(ee.Image.pixelArea()).multiply(1e6).rename('population_density_km2').setDefaultProjection(population.projection());stack=stack.addBands(native(density));available.append('population_density_km2')
    # Land-cover fractions and slope remain measured covariates, never invented
    # impervious/building density values. No interpolated labels are introduced.
    stack=stack.addBands(ee.Image.pixelLonLat()).addBands(ee.Image.pixelCoordinates(projection).rename(['grid_x','grid_y'])).clipToCollection(zones)
    raw=stack.sample(region=extent,projection=projection,numPixels=2400,seed=5011,dropNulls=False,tileScale=4,geometries=False).getInfo()
    rows=[]
    for feature in raw['features']:
        p=feature['properties']
        if isinstance(p.get('lst_c'),(int,float)) and math.isfinite(p['lst_c']):rows.append({k:v for k,v in p.items() if isinstance(v,(int,float)) and math.isfinite(v)})
    if len(rows)<40:raise HTTPException(422,'共同有效原生网格不足40个；请扩大到城市范围或延长观测时段。')
    sources=[{'id':'lst_c','title':'MOD11A1 日地表温度','dataset':city.DATASET,'resolution_m':1000,'url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD11A1','quality':'QC mandatory=0；误差等级≤2K；时段有效天数≥20%'},
      {'id':'ndvi','title':'MOD13Q1 植被指数','dataset':'MODIS/061/MOD13Q1','resolution_m':250,'url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD13Q1','quality':'SummaryQA=0；16天合成，与查询时段重叠的记录'},
      {'id':'ndbi','title':'MOD09A1 建成区光谱指数','dataset':'MODIS/061/MOD09A1','resolution_m':500,'url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD09A1','quality':'清空、无阴影/卷云/雪；NIR/SWIR最高质量；(SWIR−NIR)/(SWIR+NIR)'},
      {'id':'albedo','title':'MCD43A3 短波白天空反照率','dataset':'MODIS/061/MCD43A3','resolution_m':500,'url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MCD43A3','quality':'完整BRDF反演；以记录日期为中心的16天窗口，仅用于回顾性因子分析'},
      {'id':'landcover','title':'MCD12Q1 地表覆盖分类','dataset':'MODIS/061/MCD12Q1','year':landyear,'resolution_m':500,'url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MCD12Q1','quality':'森林1—5类、建成13类、水体17类；分类面积占比，不等于精确不透水面/建筑密度'},
      {'id':'terrain','title':'SRTM 高程与坡度','dataset':'USGS/SRTMGL1_003','resolution_m':30,'url':'https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003','quality':'原始高程与推导坡度按面积聚合'}]
    sources.extend([{'id':'built_surface_fraction','title':'GHSL 建成地表面积占比基线','dataset':'JRC/GHSL/P2023A/GHS_BUILT_S','year':geo['epoch'],'resolution_m':100,'url':'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_BUILT_S','quality':'建成面积m²除以原网格面积，再按面积聚合；使用'+str(geo['epoch'])+'年基线，未使用2025/2030外推'},
                    {'id':'population_density_km2','title':'GHSL 估算人口密度背景','dataset':'JRC/GHSL/P2023A/GHS_POP','year':geo['epoch'],'resolution_m':100,'url':'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_POP','quality':'原网格人数除以原网格面积，转为人/km²后面积加权聚合；'+str(geo['epoch'])+'年估算基线，不将抽样密度相加为总人数'}])
    return {**{k:d[k] for k in ('schema','dataset','metric','city','district','start','end','boundary_revision','boundary_code','boundary_geometry_sha256','method_revision','bounds','reference_mode')},'operation':'thermal_factors50','status':'ready','source_mode':'live','rows':rows,'features':available,'sample_count':len(rows),'sampling':{'seed':5011,'maximum':2400,'grid':'MOD11A1 original projection and transform','resampling':'各细网格因子按面积平均到MODIS温度原生网格；温度不重采样','missing':'缺测保留；模型仅使用其所需因子共同有效样本','landcover_year':landyear,'days':days},'sources':sources,'elapsed_seconds':round(time.monotonic()-began,3)}



