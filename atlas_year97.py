"""Observed monthly SUHI with shared terrain, unchanged grids and checkpoints.

Reduce a year's months together, then persist each month's sufficient
statistics using the existing month/geometry fingerprint. Failed requests split
months or administrative units, never the scientific population or resolution.
"""
import calendar,json,math,os,time
from datetime import date,timedelta
from pathlib import Path

from atlas_batches76 import atomic_json,checked_rows,fingerprint,grid_sums,reduction_too_large

FIELDS=('urban_total','rural_total',*(part+'_'+kind+'_'+value
    for part in ('day','night') for kind in ('urban','rural') for value in ('area','sum')))


class Checkpoints:
    def __init__(self,folder,persist=True):
        self.folder=Path(folder)/'batches76'
        self.persist=persist
        from atlas_cache76 import remote_enabled
        self.durable=remote_enabled()
    def key(self,path):
        return path.relative_to(self.folder).as_posix()
    def read(self,path,signature,features):
        from atlas_cache76 import remote
        if self.durable:
            saved=remote('read',self.key(path))
            if saved and saved.get('signature')==signature:
                try:rows=checked_rows(saved['rows'],features)
                except (ValueError,KeyError,TypeError):pass
                else:
                    if self.persist:atomic_json(path,saved)
                    return rows
        try:
            saved=json.loads(path.read_text('utf8'))
            if saved.get('signature')==signature:
                rows=checked_rows(saved['rows'],features)
                if self.durable and self.persist:remote('write',self.key(path),saved)
                return rows
        except (OSError,ValueError,KeyError,TypeError):pass
        return None
    def write(self,path,signature,rows,features):
        checked_rows(rows,features)
        if self.persist:
            from atlas_cache76 import remote
            saved={'signature':signature,'rows':rows}
            atomic_json(path,saved)
            if self.durable:remote('write',self.key(path),saved)
        return rows


def prepare_observation(image):
    bands=[]
    for part,band,qa in [('day','LST_Day_1km','QC_Day'),('night','LST_Night_1km','QC_Night')]:
        flags=image.select(qa)
        good=flags.bitwiseAnd(3).eq(0).And(flags.rightShift(6).bitwiseAnd(3).lte(1))
        bands.append(image.select(band).multiply(.02).subtract(273.15).updateMask(good).rename(part))
    return bands[0].addBands(bands[1]).copyProperties(image,['system:time_start'])


def calculate(year,months,folder,request=None,progress=print,only_provinces=None,persist=True,force=False):
    import ee
    from ee_transport98 import install
    install()
    from national_heat67 import prepare_scopes,area_scopes
    request=request or (lambda function:function())
    months=sorted(months)
    if (not 2019<=year<=2026 or not months or len(set(months))!=len(months)
            or any(type(month) is not int or not 1<=month<=12 or
                   date(year,month,calendar.monthrange(year,month)[1])>=date.today() for month in months)):
        raise ValueError('Only complete observation months are supported')
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    if not (folder/'scopes70.json').exists():
        prepare_scopes(folder);(folder/'scopes67.json').replace(folder/'scopes70.json')
    features=area_scopes(json.loads((folder/'scopes70.json').read_text('utf8')))
    groups={}
    for feature in features:
        province=feature['properties']['province']
        if only_provinces is None or province in only_provinces:
            groups.setdefault(province,[]).append(feature)
    if not groups:raise ValueError('No matching administrative areas')
    projection=ee.ImageCollection('MODIS/061/MOD11A1').first().select('LST_Day_1km').projection()
    epoch=min(2020,max(1975,year//5*5))
    smod=ee.Image('JRC/GHSL/P2023A/GHS_SMOD_V2-0/'+str(epoch)).select('smod_code')
    urban=smod.eq(30);rural=smod.gte(11).And(smod.lte(13))
    source_dem=ee.Image('USGS/SRTMGL1_003').select('elevation')
    dem=source_dem.reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
    slope=ee.Terrain.slope(source_dem).reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
    source=ee.ImageCollection('MODIS/061/MOD11A1').filterDate(f'{year}-01-01',f'{year+1}-01-01').map(prepare_observation)
    composites={}
    for month in months:
        first=date(year,month,1);last=date(year,month,calendar.monthrange(year,month)[1])
        observations=source.filterDate(first.isoformat(),(last+timedelta(days=1)).isoformat())
        composites[month]=observations.mean().setDefaultProjection(projection).updateMask(
            observations.count().gte(math.ceil(last.day*.2)))
    checkpoints=Checkpoints(folder,persist)
    output={month:[] for month in months}
    for province_index,(province,batch) in enumerate(groups.items(),1):
        progress(f'{year} · {province_index}/{len(groups)} · {province} · '+','.join(map(str,months)))
        whole={};missing=[]
        for month in months:
            path=checkpoints.folder/f'{year}-{month:02}'/(province+'.json')
            saved=None if force else checkpoints.read(path,fingerprint(batch,'monthly',epoch,year,month),batch)
            if saved is not None:whole[month]=saved
            else:missing.append(month)
        if missing:
            geometry={f['properties']['code']:f['geometry'] for f in batch}
            def heights(part,suffix=''):
                path=checkpoints.folder/'heights'/f'{epoch}-{province}-root{suffix}.json'
                signature=fingerprint(part,'height',epoch)
                saved=checkpoints.read(path,signature,part)
                if saved is not None:return saved
                if len(part)>6:
                    middle=len(part)//2
                    rows=heights(part[:middle],suffix+'-0')+heights(part[middle:],suffix+'-1')
                else:
                    try:
                        data=request(lambda:dem.updateMask(urban).reduceRegions(
                            collection=ee.FeatureCollection(part),reducer=ee.Reducer.mean(),
                            crs=projection,tileScale=16).map(lambda f:f.setGeometry(None)).getInfo())
                        rows=[feature['properties'] for feature in data['features']]
                    except Exception as error:
                        if not reduction_too_large(error):raise
                        if len(part)>1:
                            middle=len(part)//2
                            rows=heights(part[:middle],suffix+'-0')+heights(part[middle:],suffix+'-1')
                        else:
                            stack=dem.updateMask(urban).rename('elevation_sum').addBands(
                                ee.Image.constant(1).updateMask(dem.updateMask(urban).mask()).rename('elevation_weight'))
                            totals=grid_sums(stack,part[0],projection,path,'height',epoch,None,None,request,progress)
                            weight=totals.get('elevation_weight') or 0
                            rows=[{'code':part[0]['properties']['code'],'mean':
                                   (totals.get('elevation_sum') or 0)/weight if weight else None}]
                return checkpoints.write(path,signature,rows,part)
            height_path=checkpoints.folder/'heights'/f'{epoch}-{province}.json'
            height_signature=fingerprint(batch,'height',epoch)
            height_rows=checkpoints.read(height_path,height_signature,batch)
            if height_rows is None:
                height_rows=checkpoints.write(height_path,height_signature,heights(batch),batch)
            height_fc=ee.FeatureCollection([
                ee.Feature(ee.Geometry(geometry[row['code']]),{'mean':row['mean']})
                for row in height_rows if row.get('mean') is not None])
            reference=height_fc.reduceToImage(['mean'],ee.Reducer.first()).setDefaultProjection(projection)
            matched=rural.And(dem.subtract(reference).abs().lte(100)).And(slope.lte(5))
            area=ee.Image.pixelArea()
            constant=area.updateMask(urban).rename('urban_total').addBands(area.updateMask(matched).rename('rural_total'))
            frames={}
            for month in missing:
                stack=None
                for part in ('day','night'):
                    image=composites[month].select(part)
                    for kind,mask in [('urban',urban),('rural',matched)]:
                        valid=area.updateMask(mask).updateMask(image.mask())
                        values=valid.rename(part+'_'+kind+'_area').addBands(image.multiply(valid).rename(part+'_'+kind+'_sum'))
                        stack=values if stack is None else stack.addBands(values)
                frames[month]=stack
            def reduce(part,wanted,suffix=''):
                rows_by_month={};todo=[]
                for month in wanted:
                    path=checkpoints.folder/f'{year}-{month:02}'/f'{province}-root{suffix}.json'
                    saved=None if force else checkpoints.read(path,fingerprint(part,'monthly',epoch,year,month),part)
                    if saved is not None:rows_by_month[month]=saved
                    else:todo.append(month)
                if not todo:return rows_by_month
                if len(part)>6:
                    middle=len(part)//2
                    left=reduce(part[:middle],todo,suffix+'-0');right=reduce(part[middle:],todo,suffix+'-1')
                    computed={month:left[month]+right[month] for month in todo}
                else:
                    stack=constant
                    for month in todo:
                        frame=frames[month]
                        stack=stack.addBands(frame.rename(frame.bandNames().map(lambda name:ee.String(f'm{month:02}_').cat(ee.String(name)))))
                    try:
                        data=request(lambda:stack.reduceRegions(collection=ee.FeatureCollection(part),
                            reducer=ee.Reducer.sum(),crs=projection,tileScale=16).map(lambda f:f.setGeometry(None)).getInfo())
                        raw=[feature['properties'] for feature in data['features']]
                        checked_rows(raw,part)
                        props={f['properties']['code']:f['properties'] for f in part}
                        computed={month:[{**props[row['code']],**{field:row.get(field if field in ('urban_total','rural_total')
                            else f'm{month:02}_'+field) for field in FIELDS}} for row in raw] for month in todo}
                    except Exception as error:
                        reason=str(getattr(error,'detail',error)).lower()
                        if not reduction_too_large(error) and 'memory limit exceeded' not in reason:raise
                        progress(f'{year} · {province} · 调整请求批次：{len(todo)} 月 / {len(part)} 个行政单元')
                        if len(todo)>1:
                            middle=len(todo)//2
                            computed={**reduce(part,todo[:middle],suffix),**reduce(part,todo[middle:],suffix)}
                        elif len(part)>1:
                            middle=len(part)//2
                            left=reduce(part[:middle],todo,suffix+'-0');right=reduce(part[middle:],todo,suffix+'-1')
                            computed={month:left[month]+right[month] for month in todo}
                        else:
                            month=todo[0]
                            path=checkpoints.folder/f'{year}-{month:02}'/f'{province}-root{suffix}.json'
                            computed={month:[grid_sums(constant.addBands(frames[month]),part[0],projection,path,
                                'monthly',epoch,year,month,request,progress)]}
                for month,rows in computed.items():
                    path=checkpoints.folder/f'{year}-{month:02}'/f'{province}-root{suffix}.json'
                    rows_by_month[month]=checkpoints.write(path,fingerprint(part,'monthly',epoch,year,month),rows,part)
                return rows_by_month
            for index in range(0,len(missing),12):
                completed=reduce(batch,missing[index:index+12])
                for month,rows in completed.items():
                    path=checkpoints.folder/f'{year}-{month:02}'/(province+'.json')
                    whole[month]=checkpoints.write(path,fingerprint(batch,'monthly',epoch,year,month),rows,batch)
                    progress(f'{year}-{month:02} · {province} · {len(rows)} 个行政单元已保存')
        for month in months:output[month].extend(whole[month])
    selected=[feature for batch in groups.values() for feature in batch]
    for rows in output.values():checked_rows(rows,selected)
    return output


def job(query,run_gee=None):
    import logging
    if run_gee:run_gee(lambda:None)
    if query.start.year!=query.end.year:raise ValueError('Use one observed calendar year per request')
    year=query.start.year;months=list(query.atlas_months)
    if any(month>query.end.month for month in months):raise ValueError('Requested month is outside the observation period')
    folder=Path(os.getenv('MELON_ATLAS67_CACHE_DIR','/tmp/melon-atlas67'))
    rows=calculate(year,months,folder,request=run_gee,
        progress=lambda text:logging.getLogger('uvicorn.error').info('National year: %s',text))
    return {'status':'ready','source_mode':'live','year':year,'months':sorted(rows),
            'units_per_month':{str(month):len(value) for month,value in rows.items()},
            'statistics_only':True,'method_revision':'nationwide-monthly-urban-rural67-v1',
            'execution':'shared-terrain-year97','created':time.time()}


def month_job(query,run_gee=None):
    """Keep the installed monthly coordinator while preparing its whole year."""
    import logging
    import national_heat67
    if run_gee:run_gee(lambda:None)
    year=query.start.year
    if 2019<=year<=2026:
        months=[month for month in range(1,13)
                if date(year,month,calendar.monthrange(year,month)[1])<date.today()]
        calculate(year,months,Path(os.getenv('MELON_ATLAS67_CACHE_DIR','/tmp/melon-atlas67')),
            request=run_gee,progress=lambda text:logging.getLogger('uvicorn.error').info('National year: %s',text))
    result=national_heat67.job(query,run_gee=run_gee,render=False)
    result['execution']='shared-terrain-year97'
    return result

