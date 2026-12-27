import io,urllib.request as U,zipfile,json
class H(io.RawIOBase):
    def __init__(s,u):
        s.u=u;s.p=0;r=U.urlopen(U.Request(u,headers={"Range":"bytes=0-0"}),timeout=60);s.n=int(r.headers["Content-Range"].split("/")[1])
    def seekable(s):return True
    def readable(s):return True
    def seek(s,o,w=0):s.p=o if w==0 else s.p+o if w==1 else s.n+o;return s.p
    def tell(s):return s.p
    def readinto(s,b):
        if s.p>=s.n:return 0
        e=min(s.n,s.p+len(b))-1;d=U.urlopen(U.Request(s.u,headers={"Range":f"bytes={s.p}-{e}"}),timeout=120).read();b[:len(d)]=d;s.p+=len(d);return len(d)
def Z(rec,f):return zipfile.ZipFile(io.BufferedReader(H(f"https://zenodo.org/api/records/{rec}/files/{f}/content"),1<<20))
