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

def _heat_geometry49(query,feature):
    epoch=min(2020,max(1975,(query.start.year//5)*5))
    code=str(feature['properties']['adcode'])
    if code.endswith('0000') and code not in ('110000','120000','310000','500000'):
        raise HTTPException(422,'省级范围请先选择研究城市；省内各城市不能合并为一个城区。')
    key=hashlib.sha256(json.dumps([HEAT_REVISION49,code,epoch,feature['geometry']],sort_keys=True,separators=(',',':')).encode()).hexdigest()
    path=Path(os.getenv('MELON_QUERY_CACHE_DIR','/tmp/melon-query-cache'))/('heat-geometry49-'+key+'.json')
    with _heat_geometry_lock49:
        if key in _heat_geometries49:return copy.deepcopy(_heat_geometries49[key])
        try:
            saved=json.loads(path.read_text(encoding='utf-8'))
            if saved.get('revision')==HEAT_REVISION49:
                _heat_geometries49[key]=saved;return copy.deepcopy(saved)
        except (OSError,ValueError):pass
        scope=ee.Geometry(feature['geometry']);smod=ee.Image(HEAT_SMOD49+'/'+str(epoch)).select('smod_code');proj=smod.projection()
        def vectors(mask,area):
            return mask.selfMask().toInt().reduceToVectors(reducer=ee.Reducer.countEvery(),geometry=area,crs=proj,geometryType='polygon',geometryInNativeProjection=True,eightConnected=True,bestEffort=False,maxPixels=2e7,tileScale=4)
        centres=vectors(smod.eq(30),scope).map(lambda f:f.set('area49',f.geometry().area(30))).sort('area49',False)
        first=ee.Dictionary({'feature':ee.Algorithms.If(centres.size().gt(0),centres.first(),None)}).getInfo()['feature']
        if first is None:raise HTTPException(422,'所选范围没有GHSL城市中心区，保留温度与植被结果；可选择所属城市查看城郊温差。')
        def points(v):
            if isinstance(v,list) and len(v)>=2 and isinstance(v[0],(int,float)):yield v
            elif isinstance(v,list):
                for item in v:yield from points(item)
        longitudes=[ee.Feature(centres.first()).geometry().centroid(1).transform('EPSG:4326',1).coordinates().getInfo()[0]]
        zone=max(1,min(60,int(((min(longitudes)+max(longitudes))/2+180)//6)+1))
        local=ee.Projection('EPSG:'+str(32600+zone))
        core=ee.Feature(centres.first()).geometry().transform(local,1);target=core.area(1,local)
        dem=ee.Image('USGS/SRTMGL1_003').select('elevation')
        elevation=dem.reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(proj)
        slope=ee.Terrain.slope(dem).reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(proj)
        core_elevation=ee.Number(elevation.reduceRegion(reducer=ee.Reducer.mean(),geometry=core,crs=proj,maxPixels=2e7).get('elevation'))
        eligible=smod.gte(11).And(smod.lte(13)).And(elevation.subtract(core_elevation).abs().lte(100)).And(slope.lte(5))
        rural_geometry=vectors(eligible,core.buffer(50000,ee.ErrorMargin(1,'projected'),local)).map(lambda f:f.setGeometry(f.geometry().transform(local,1))).geometry(1).difference(core,1,local)
        # Each iteration reuses vector geometry. No raster coarsening or bestEffort.
        low=ee.Number(0);high=ee.Number(50000)
        for _ in range(15):
            middle=low.add(high).divide(2)
            a=core.buffer(middle,ee.ErrorMargin(1,'projected'),local).difference(core,1,local).intersection(rural_geometry,1,local).area(1,local)
            reaches=a.gte(target)
            high=ee.Number(ee.Algorithms.If(reaches,middle,high));low=ee.Number(ee.Algorithms.If(reaches,low,middle))
        rural=core.buffer(high,ee.ErrorMargin(1,'projected'),local).difference(core,1,local).intersection(rural_geometry,1,local)
        raw=ee.Dictionary({'urban':core.transform('EPSG:4326',1),'rural':rural.transform('EPSG:4326',1),'urban_area_m2':target,'rural_area_m2':rural.area(1,local),'maximum_rural_area_m2':rural_geometry.area(1,local),'radius_m':high,'urban_elevation_m':core_elevation,'rural_elevation_m':elevation.reduceRegion(reducer=ee.Reducer.mean(),geometry=rural,crs=proj,maxPixels=2e7).get('elevation'),'overlap_m2':core.intersection(rural,1,local).area(1,local)}).getInfo()
        if raw['urban_area_m2']<4e6:raise HTTPException(422,'城市中心区面积不足4平方公里，当前1公里温度产品不适合计算该范围的城郊温差。')
        ratio=raw['rural_area_m2']/raw['urban_area_m2']
        if abs(ratio-1)>.02 or raw['overlap_m2']>max(100,raw['urban_area_m2']*.0001):raise HTTPException(422,'城郊划分校验未通过：面积比 '+str(round(ratio,5))+'，交叠 '+str(round(raw['overlap_m2']))+'平方米；50公里内可用乡村 '+str(round(raw['maximum_rural_area_m2']/1e6,2))+'平方公里。')
        if len(json.dumps(raw))>2_000_000:raise HTTPException(422,'城郊边界过于复杂，当前计算未通过边界大小检查。')
        saved={**raw,'revision':HEAT_REVISION49,'epoch':epoch,'boundary_code':code,'area_ratio':ratio,'geometry_key':key}
        path.parent.mkdir(parents=True,exist_ok=True);temporary=path.with_suffix('.tmp');temporary.write_text(json.dumps(saved,allow_nan=False),encoding='utf-8');os.replace(temporary,path)
        _heat_geometries49[key]=saved;return copy.deepcopy(saved)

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
