"""Read verified official mainland city/county polygons without network calls."""
import copy,json,zipfile,io,hashlib
from functools import lru_cache
from pathlib import Path
PATH=Path(__file__).resolve().parent/'official_boundaries36.zip'
ARCHIVE_SHA256='f6b02c46b4cefcd28a9ce6fecac91e05ddb6f833cc50dee8e8a35969fe8fcd4e'

@lru_cache(maxsize=1)
def _archive():
    if PATH.is_file():raw=PATH.read_bytes()
    else:
        parts=sorted(PATH.parent.glob('official_boundaries36.part*'))
        if not parts:raise ValueError('官方行政边界数据包未安装。')
        raw=b''.join(p.read_bytes() for p in parts)
    if hashlib.sha256(raw).hexdigest()!=ARCHIVE_SHA256:raise ValueError('官方行政边界数据包校验失败，请重新安装。')
    return zipfile.ZipFile(io.BytesIO(raw))

@lru_cache(maxsize=1)
def manifest():
    return json.loads(_archive().read('manifest.json'))

@lru_cache(maxsize=48)
def _collection(name):
    return json.loads(_archive().read(name))

def collection(code,level):
    name=str(code)+'-'+str(level)+'.json'
    if str(code)+'-'+str(level) not in manifest()['files']:raise ValueError('本地官方边界数据包缺少行政区 '+str(code)+'，请更新边界数据包。')
    return copy.deepcopy(_collection(name))

def feature(code):
    name=manifest()['index'].get(str(code))
    if name is None:return None
    row=next((f for f in _collection(name)['features'] if str(f.get('properties',{}).get('adcode'))==str(code) and f.get('geometry',{}).get('type') in ('Polygon','MultiPolygon')),None)
    return copy.deepcopy(row)

def coverage():
    data=manifest();return {'source':'国家地理信息公共服务平台（天地图）','collections':data['collections'],'polygons':data['features'],'network_required':False}
