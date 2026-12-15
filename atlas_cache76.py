"""Signed, bounded intermediate-cache exchange with the platform's disk."""
import hashlib
import hmac
import json
import os
import re
import secrets
import time
from pathlib import Path

KEY = re.compile(
    r'(?:heights/(?:19[7-9][05]|20[0-2][05])-\d{6}|20\d{2}-(?:0[1-9]|1[0-2])/\d{6})'
    r'(?:-root(?:-[01]){0,8}|-\d{6}-grid(?:-[01]){0,16})?\.json')
LIMIT = 1_000_000


def encoded(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False,
                      allow_nan=False, separators=(',', ':')).encode()


def sign(secret, raw):
    return hmac.new(secret.encode(), raw, hashlib.sha256).hexdigest()


def remote_enabled():
    return (os.getenv('RENDER_SERVICE_ID', '').startswith('srv-')
            or os.getenv('RENDER') == 'true')


def remote(action, key, value=None):
    import requests
    if not KEY.fullmatch(key):
        raise ValueError('Invalid atlas cache key')
    secret = os.getenv('WORKER_TOKEN', '').strip()
    if not secret:
        raise ValueError('Atlas cache authentication unavailable')
    request_id = secrets.token_hex(16)
    raw = encoded(dict(id=request_id, timestamp=time.time(), action=action,
                       key=key, value=value))
    if len(raw) > LIMIT:
        raise ValueError('Atlas intermediate result is too large')
    url = os.getenv('MELON_ATLAS_CACHE_URL',
                    'http://43.142.162.48:7862/api/worker-atlas76/cache')
    try:
        response = requests.post(url, data=raw,
                                 headers={'Content-Type': 'application/json',
                                          'X-Melon-Signature': sign(secret, raw)},
                                 timeout=(5, 20), allow_redirects=False)
        if (len(response.content) > LIMIT or not hmac.compare_digest(
                response.headers.get('X-Melon-Response-Signature', ''),
                sign(secret, response.content))):
            raise ValueError('Atlas cache response authentication failed')
        result = response.json()
        if response.status_code != 200 or result.get('id') != request_id:
            raise ValueError('Atlas intermediate cache is unavailable')
        return result.get('value')
    except requests.RequestException:
        raise ValueError('Atlas intermediate cache connection unavailable') from None


def install_cache76(web, root):
    from fastapi import HTTPException, Request
    from fastapi.responses import Response
    from atlas_batches76 import atomic_json
    folder = Path(root)/'national-heat67'/'batches76'

    @web.post('/api/worker-atlas76/cache')
    async def exchange(request: Request):
        chunks, size = [], 0
        async for chunk in request.stream():
            size += len(chunk)
            if size > LIMIT:
                raise HTTPException(413)
            chunks.append(chunk)
        raw = b''.join(chunks)
        secret = os.getenv('WORKER_TOKEN', '').strip()
        if not secret or not hmac.compare_digest(
                request.headers.get('x-melon-signature', ''), sign(secret, raw)):
            raise HTTPException(401, 'Invalid atlas cache signature')
        try:
            body = json.loads(raw)
            if (set(body) != {'id', 'timestamp', 'action', 'key', 'value'}
                    or not re.fullmatch('[0-9a-f]{32}', body['id'])
                    or type(body['timestamp']) not in (int, float)
                    or not abs(time.time()-body['timestamp']) <= 300
                    or not KEY.fullmatch(body['key'])
                    or body['action'] not in ('read', 'write')):
                raise ValueError('Invalid cache exchange')
            path = folder/body['key']
            value = body['value']
            if body['action'] == 'write':
                if (set(value) != {'signature', 'rows'}
                        or not re.fullmatch('[0-9a-f]{64}', value['signature'])
                        or not isinstance(value['rows'], list)
                        or len(value['rows']) > 100):
                    raise ValueError('Invalid intermediate data')
                atomic_json(path, value)
            else:
                try:
                    value = json.loads(path.read_text('utf8'))
                except (OSError, ValueError):
                    value = None
        except (ValueError, TypeError, KeyError):
            raise HTTPException(422, 'Invalid atlas cache request') from None
        result = encoded(dict(id=body['id'], value=value))
        return Response(result, media_type='application/json',
                        headers={'X-Melon-Response-Signature': sign(secret, result),
                                 'Cache-Control': 'no-store'})
