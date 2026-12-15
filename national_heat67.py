"""Nationwide monthly surface urban heat: full official geography, no city sample.

Month composites on the MOD11A1 native grid. All GHSL class-30 urban pixels
inside each administrative unit are compared with its terrain-matched rural
class-11..13 pixels. This atlas does not claim daily paired observations; those
remain the detailed regional research method.
"""
import json,math,calendar,time,base64
from pathlib import Path
from datetime import date,timedelta
REGIONS=['华北','东北','华东','华中','华南','西南','西北']
PALETTE=['1364ba','36bde3','b9f4ed','fff1bc','ffbd55','f3703e','c52539']
REVISION='nationwide-monthly-urban-rural67-v1'
COMPUTE_TOLERANCE=.003

def area_scopes(raw):
 """Official map collections also include line symbols, not admin areas."""
 features=[f for f in raw['features'] if f.get('geometry',{}).get('type') in ('Polygon','MultiPolygon')]
 if len({f['properties']['code'] for f in features})!=len(features):raise ValueError('Duplicate administrative area')
 return features

def prepare_scopes(folder):
 from official_boundaries36 import collection
 from shapely.geometry import shape,mapping
 regions={'华北':['11','12','13','14','15'],'东北':['21','22','23'],'华东':['31','32','33','34','35','36','37','71'],'华中':['41','42','43'],'华南':['44','45','46','81','82'],'西南':['50','51','52','53','54'],'西北':['61','62','63','64','65']}
 features=[]
 for province in json.loads(Path(__file__).with_name('home_national_boundaries.json').read_text('utf8'))['features']:
  pc=str(province['properties'].get('adcode') or province['properties'].get('code'));region=next(k for k,v in regions.items() if pc[:2] in v)
  rows=[province] if pc[:2] in ['11','12','31','50','71','81','82'] else collection(pc,1)['features']
  for f in rows:
   if f.get('geometry',{}).get('type') not in ('Polygon','MultiPolygon'):continue
   p=f['properties'];features.append({'type':'Feature','properties':{'code':str(p.get('adcode') or p.get('code')),'name':p.get('name',pc),'province':pc,'region':region},'geometry':mapping(shape(f['geometry']).simplify(COMPUTE_TOLERANCE,preserve_topology=True))})
 (folder/'scopes67.json').write_text(json.dumps({'type':'FeatureCollection','features':features},ensure_ascii=False,separators=(',',':')),'utf8')

def calculate(year,month,folder,progress=print):
 import ee
 folder=Path(folder);folder.mkdir(exist_ok=True,parents=True)
 if not (folder/'scopes70.json').is_file():
  prepare_scopes(folder);(folder/'scopes67.json').replace(folder/'scopes70.json')
 first=date(year,month,1);last=date(year,month,calendar.monthrange(year,month)[1]);days=(last-first).days+1
 raw=json.loads((folder/'scopes70.json').read_text('utf8'));raw['features']=area_scopes(raw);props={f['properties']['code']:f['properties'] for f in raw['features']};geometries={f['properties']['code']:f['geometry'] for f in raw['features']}
 fc=ee.FeatureCollection(raw['features']);bounds=[[[p[0],p[1]] for f in raw['features'] for polygon in (f['geometry']['coordinates'] if f['geometry']['type']=='MultiPolygon' else [f['geometry']['coordinates']]) for ring in polygon for p in ring]]
 points=bounds[0];w,e=min(p[0] for p in points),max(p[0] for p in points);s,n=min(p[1] for p in points),max(p[1] for p in points)
 projection=ee.ImageCollection('MODIS/061/MOD11A1').first().select('LST_Day_1km').projection()
 epoch=min(2020,max(1975,year//5*5));smod=ee.Image('JRC/GHSL/P2023A/GHS_SMOD_V2-0/'+str(epoch)).select('smod_code')
 urban=smod.eq(30);rural=smod.gte(11).And(smod.lte(13))
 # As in the validated regional method, finish the 30m-to-MODIS aggregation
 # before applying land-cover masks. Merely changing the default projection
 # leaves the mask operation requesting oversized 30m intermediates.
 dem=ee.Image('USGS/SRTMGL1_003').select('elevation').reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
 slope=ee.Terrain.slope(ee.Image('USGS/SRTMGL1_003')).reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
 # Native-grid DEM controls the rural reference, not the raster's colours.
 # Materialize the 375 scalar urban heights first. Nesting a national
 # reduceRegions inside reduceToImage inside another reduceRegions forces
 # Earth Engine to request an oversized intermediate reprojection.
 progress('计算各行政单元城区平均高程')
 height_rows=dem.updateMask(urban).reduceRegions(collection=fc,reducer=ee.Reducer.mean(),crs=projection,tileScale=8).map(lambda f:f.setGeometry(None)).getInfo()
 height_features=[ee.Feature(ee.Geometry(geometries[f['properties']['code']]),{'mean':f['properties']['mean']}) for f in height_rows['features'] if f['properties'].get('mean') is not None]
 progress('城区平均高程已完成：'+str(len(height_features))+'个单元')
 matched=ee.FeatureCollection(height_features);urban_height=matched.reduceToImage(['mean'],ee.Reducer.first()).setDefaultProjection(projection)
 rural=rural.And(dem.subtract(urban_height).abs().lte(100)).And(slope.lte(5))
 def prepare(im):
  bands=[]
  for part,band,qa in [('day','LST_Day_1km','QC_Day'),('night','LST_Night_1km','QC_Night')]:
   flag=im.select(qa);good=flag.bitwiseAnd(3).eq(0).And(flag.rightShift(6).bitwiseAnd(3).lte(1))
   bands.append(im.select(band).multiply(.02).subtract(273.15).updateMask(good).rename(part))
  return bands[0].addBands(bands[1]).copyProperties(im,['system:time_start'])
 source=ee.ImageCollection('MODIS/061/MOD11A1').filterDate(first.isoformat(),(last+timedelta(days=1)).isoformat()).map(prepare)
 progress('全国月合成与地形匹配乡村参考计算')
 composite=source.mean().setDefaultProjection(projection).updateMask(source.count().gte(math.ceil(days*.2)))
 area=ee.Image.pixelArea();stack=area.updateMask(urban).rename('urban_total').addBands(area.updateMask(rural).rename('rural_total'))
 for part in ['day','night']:
  image=composite.select(part)
  for label,mask in [('urban',urban),('rural',rural)]:
   valid=area.updateMask(mask).updateMask(image.mask())
   stack=stack.addBands(valid.rename(part+'_'+label+'_area')).addBands(image.multiply(valid).rename(part+'_'+label+'_sum'))
 # Only numbers return to the small Worker; the original computation geometry
 # is already held locally and need not be returned by Earth Engine again.
 raw_stats=stack.reduceRegions(collection=fc,reducer=ee.Reducer.sum(),crs=projection,tileScale=8).map(lambda f:f.setGeometry(None)).getInfo()
 cities=[];refs=[]
 for feature in raw_stats['features']:
  p=feature['properties'];code=p['code'];item={**props[code]}
  reference={}
  for part in ['day','night']:
   ua=p.get(part+'_urban_area') or 0;ra=p.get(part+'_rural_area') or 0;ut=p.get('urban_total') or 0;rt=p.get('rural_total') or 0
   ok=ua>=5e6 and ra>=5e6 and ua>=ut*.2 and ra>=rt*.2
   u=p.get(part+'_urban_sum',0)/ua if ua else None;r=p.get(part+'_rural_sum',0)/ra if ra else None
   item[part]={'uhi_c':u-r if ok else None,'urban_c':u if ok else None,'rural_c':r if ok else None,'urban_area_km2':ua/1e6,'rural_area_km2':ra/1e6,'urban_coverage':ua/ut if ut else 0,'rural_coverage':ra/rt if rt else 0,'status':'ready' if ok else 'unavailable'}
   if ok:reference[part]=r
  cities.append(item)
  refs.append(ee.Feature(ee.Geometry(geometries[code]),{'code':code,**reference}))
 progress('全域参考已完成：'+str(len(cities))+'个行政单元；生成热岛栅格')
 ref_fc=ee.FeatureCollection(refs);images={}
 output={
  'revision':REVISION,'source_mode':'live','status':'ready','year':year,'month':month,'start':first.isoformat(),'end':last.isoformat(),'code':'100000','bounds':[[s,w],[n,e]],'cities':cities,'total_units':len(cities),'regions':REGIONS,
  'method':{'title':'月合成城市—乡村地表温差','formula':'SUHI = Turban,monthly − Trural,monthly','urban':'GHSL SMOD=30；行政范围内全部城市中心网格','rural':'同一行政范围内GHSL=11—13；与城区平均高程差≤100m，坡度≤5°','quality':'MOD11A1 mandatory QA=0，LST误差等级≤2K；每网格当月至少20%有效日期；城乡均至少5km²、有效面积至少20%','aggregation':'城市指标为全部城区有效面积加权均温减乡村有效面积加权均温；七区按城市等权汇总并保留城市分布；栅格为各像元相对本行政区乡村均温的温差','resolution_m':1000,'compute_geometry_tolerance_degrees':COMPUTE_TOLERANCE,'ghsl_epoch':epoch,'temporal_support':'质量筛选后的月合成，非逐日同日城郊配对；详细地区研究采用同日配对方法'},
  'sources':[{'name':'NASA MOD11A1 V6.1','url':'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD11A1'},{'name':'JRC GHSL SMOD V2.0','url':'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_SMOD_V2-0'},{'name':'SRTM高程','url':'https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003'}],
  'map_scale':{'minimum':-5,'maximum':5,'unit':'℃','palette':PALETTE,'label':'相对本行政区乡村均温的地表温差'},'created':time.time()}
 for part in ['day','night']:
  reference=ref_fc.filter(ee.Filter.notNull([part])).reduceToImage([part],ee.Reducer.first()).setDefaultProjection(projection)
  anomaly=composite.select(part).subtract(reference).rename('suhi')
  # Complete national grid, clipped by the original official polygons.
  visual=anomaly.clipToCollection(fc).visualize(min=-5,max=5,palette=PALETTE,forceRgbOutput=True)
  radius=6378137;left,right=[math.radians(v)*radius for v in [w,e]];bottom,top=[math.log(math.tan(math.pi/4+math.radians(v)/2))*radius for v in [s,n]]
  pixel=max(right-left,top-bottom)/1100;width=math.ceil((right-left)/pixel);height=math.ceil((top-bottom)/pixel)
  grid={'dimensions':{'width':width,'height':height},'affineTransform':{'scaleX':(right-left)/width,'shearX':0,'translateX':left,'shearY':0,'scaleY':-(top-bottom)/height,'translateY':top},'crsCode':'EPSG:3857'}
  content=ee.data.computePixels({'expression':visual,'fileFormat':'PNG','grid':grid})
  if not content.startswith(b'\x89PNG\r\n\x1a\n'):raise ValueError('Invalid national raster')
  name=f'{year}-{month:02}-{part}.png';(folder/name).write_bytes(content);images[part]=name
  progress(part+' 全国热岛影像完成')
 output['images']=images
 target=folder/f'{year}-{month:02}.json';target.write_text(json.dumps(output,ensure_ascii=False,allow_nan=False,separators=(',',':')),'utf8')
 return output

def job(query,download_map=None):
 import os
 import logging,resource
 def progress(s):logging.getLogger('uvicorn.error').info('National atlas: %s; peak RSS %.1f MB',s,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 folder=Path(os.getenv('MELON_ATLAS67_CACHE_DIR','/tmp/melon-atlas67'));result=calculate(query.start.year,query.start.month,folder,progress=progress)
 result['image_data']={part:base64.b64encode((folder/name).read_bytes()).decode('ascii') for part,name in result['images'].items()}
 return result
