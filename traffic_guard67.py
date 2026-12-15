"""Fail-closed egress guard for the existing authenticated Render Worker."""
import hashlib,hmac,ipaddress,json,os,secrets,threading,time
from collections import deque
from urllib.parse import urlsplit
import requests
from fastapi.responses import JSONResponse

class OutboundPaused67(ValueError):pass
_installed=False;_local=threading.local()
_stats_lock=threading.Lock();_stats={'checks':0,'total_seconds':0.,'maximum_seconds':0.}

def reserve_outbound67(uri,body=None):
 host=(urlsplit(str(uri)).hostname or '').lower()
 if not (host.endswith('.googleapis.com') or host in ('accounts.google.com','earthengine.google.com')):return
 if body is None:size=0
 elif isinstance(body,str):size=len(body.encode())
 elif isinstance(body,(bytes,bytearray,memoryview)):size=len(body)
 else:raise OutboundPaused67('无法确认外发数据大小，已停止本次计算。')
 if size>16_000_000:raise OutboundPaused67('本次GEE计算请求过大，已停止外发。')
 secret=os.getenv('WORKER_TOKEN','').strip()
 if not secret:raise OutboundPaused67('取数鉴权未配置，未启动远端计算。')
 item={'id':secrets.token_hex(16),'scope':os.getenv('RENDER_SERVICE_ID','srv-dcemke0473hc738g7gn0'),'timestamp':time.time(),'host':host,'operation':urlsplit(str(uri)).path.rsplit('/',1)[-1][:100] or 'http','bytes':size+4096}
 raw=json.dumps(item,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode();sig=hmac.new(secret.encode(),raw,hashlib.sha256).hexdigest()
 endpoint=os.getenv('MELON_TRAFFIC_LEDGER_URL','http://43.142.162.48:7862/api/worker-traffic67/reserve')
 if not hasattr(_local,'session'):_local.session=requests.Session()
 started=time.perf_counter()
 try:
  response=_local.session.post(endpoint,data=raw,headers={'Content-Type':'application/json','X-Melon-Signature':sig},timeout=(5,10),allow_redirects=False)
  expected=hmac.new(secret.encode(),response.content,hashlib.sha256).hexdigest()
  if not hmac.compare_digest(response.headers.get('X-Melon-Response-Signature',''),expected):raise OutboundPaused67('流量保护服务未通过验证，已暂停新的远端计算。')
  result=response.json()
  if result.get('id')!=item['id']:raise OutboundPaused67('流量凭据不匹配，已暂停远端计算。')
  if response.status_code!=200 or result.get('allowed') is not True:raise OutboundPaused67('已达到远端取数流量预算，缓存结果可继续查看。')
 except requests.RequestException:raise OutboundPaused67('流量保护服务暂不可用，已暂停新的远端计算。') from None
 except (ValueError,TypeError) as e:
  if isinstance(e,OutboundPaused67):raise
  raise OutboundPaused67('流量保护响应无效，已暂停远端计算。') from None
 finally:
  elapsed=time.perf_counter()-started
  with _stats_lock:
   _stats['checks']+=1;_stats['total_seconds']+=elapsed;_stats['maximum_seconds']=max(_stats['maximum_seconds'],elapsed)

def install_traffic_guard67(app):
 global _installed
 if not _installed:
  import httplib2
  original=httplib2.Http.request
  def guarded(self,uri,method='GET',body=None,*args,**kwargs):
   reserve_outbound67(uri,body);return original(self,uri,method,body,*args,**kwargs)
  httplib2.Http.request=guarded;_installed=True
  # PNG downloads use requests rather than the Earth Engine httplib2 transport.
  send=requests.sessions.Session.send
  def guarded_send(self,request,**kwargs):
   host=(urlsplit(request.url).hostname or '').lower()
   if host.endswith('.googleapis.com') or host in ('accounts.google.com','earthengine.google.com'):reserve_outbound67(request.url,request.body)
   return send(self,request,**kwargs)
  requests.sessions.Session.send=guarded_send
 lock=threading.Lock();submissions=deque()
 @app.middleware('http')
 async def protected_data(request,call_next):
  path=request.url.path
  # Health probes remain cheap. Every data/compute endpoint needs the private
  # server token, including the former public national snapshot endpoints.
  public=path in ('/','/health') and request.method in ('GET','HEAD')
  if not public:
   expected=os.getenv('WORKER_TOKEN','').strip();given=request.headers.get('authorization','')
   if not expected or not hmac.compare_digest(given.encode(),('Bearer '+expected).encode()):return JSONResponse({'detail':'Private data endpoint'},status_code=401)
   allowed=os.getenv('MELON_ALLOWED_CLIENTS','43.142.162.48/32,127.0.0.1/32,::1/128').split(',')
   try:
    client=ipaddress.ip_address(request.client.host)
    if not any(client in ipaddress.ip_network(s.strip(),strict=False) for s in allowed if s.strip()):return JSONResponse({'detail':'Client not allowed'},status_code=403)
   except ValueError:return JSONResponse({'detail':'Client address unavailable'},status_code=403)
   if request.method=='POST':
    try:length=int(request.headers.get('content-length','0'))
    except ValueError:return JSONResponse({'detail':'Invalid request size'},status_code=400)
    if length>5_000_000:return JSONResponse({'detail':'Request too large'},status_code=413)
    now=time.monotonic()
    with lock:
     while submissions and submissions[0]<now-60:submissions.popleft()
     if len(submissions)>=32:return JSONResponse({'detail':'Too many new requests; retry after one minute'},status_code=429,headers={'Retry-After':'60'})
     submissions.append(now)
  return await call_next(request)
 from starlette.middleware.gzip import GZipMiddleware
 app.add_middleware(GZipMiddleware,minimum_size=1000)
 @app.get('/private/traffic-performance')
 def traffic_performance():
  with _stats_lock:d=dict(_stats)
  d['average_seconds']=d['total_seconds']/d['checks'] if d['checks'] else None
  return d
