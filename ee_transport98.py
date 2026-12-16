"""Losslessly compress large EE read expressions before existing egress checks."""
import gzip,threading
from urllib.parse import urlsplit
import requests

_lock=threading.RLock()
_installed=False
_stats={'compressed_requests':0,'json_bytes':0,'wire_bytes':0}
_reads=(':compute',':computePixels',':computeFeatures')

def install():
 global _installed
 with _lock:
  if _installed:return
  original=requests.sessions.Session.send
  def compressed(self,request,**kwargs):
   parsed=urlsplit(request.url)
   body=request.body
   raw=body.encode('utf8') if isinstance(body,str) else body
   if (request.method=='POST' and parsed.hostname=='earthengine.googleapis.com'
       and parsed.path.endswith(_reads) and isinstance(raw,bytes) and 4096<=len(raw)<=16_000_000
       and not request.headers.get('Content-Encoding')):
    zipped=gzip.compress(raw,compresslevel=6,mtime=0)
    if len(zipped)+128<len(raw):
     request=request.copy();request.body=zipped
     request.headers['Content-Encoding']='gzip'
     request.headers['Content-Length']=str(len(zipped))
     with _lock:
      _stats['compressed_requests']+=1
      _stats['json_bytes']+=len(raw);_stats['wire_bytes']+=len(zipped)
   return original(self,request,**kwargs)
  requests.sessions.Session.send=compressed
  _installed=True

def health():
 with _lock:return {'lossless_gzip':_installed,**_stats}

