import zipfile, hashlib, os, sys
src = sys.argv[1]; out = sys.argv[2]
if os.path.exists(out): os.remove(out)
with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
    for root, dirs, files in os.walk(src):
        for fn in files:
            fp = os.path.join(root, fn)
            z.write(fp, os.path.relpath(fp, '.'))
h = hashlib.sha256()
with open(out,'rb') as f:
    for chunk in iter(lambda: f.read(1<<20), b''):
        h.update(chunk)
print('sha256', h.hexdigest()); print('bytes', os.path.getsize(out))
