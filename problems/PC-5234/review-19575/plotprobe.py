"""Optional plot readback using Poppler pdftoppm at 144 dpi and Pillow.
Run as python plotprobe.py <local copy of arXiv:2310.07696.pdf>.
"""
import sys,subprocess,io,hashlib
from PIL import Image
from pathlib import Path
def page(data,n):
    raw=subprocess.check_output(['pdftoppm','-r','144','-f',str(n),'-l',str(n),'-singlefile','-'],input=data)
    img=Image.open(io.BytesIO(raw)).convert('RGB')
    assert img.size==(1224,1584),img.size
    return img
def inspect(img,centers,lo,hi):
    for x in centers:
        def rows(i):
            return [v for u in range(int(x)-1,int(x)+3) for v in range(lo,hi) if (lambda c: all(c[i]-c[j]>70 for j in range(3) if j!=i))(img.getpixel((u,v)))]
        for i in (0,2):
            y=rows(i)
            if y:print(x,lo,('red' if not i else 'blue'),len(y),min(y),round(sum(y)/len(y),2),max(y))
def run(data):
    print("PDF SHA-256",hashlib.sha256(data).hexdigest())
    p=page(data,4)
    for lo,hi in [(446,661),(750,965)]:inspect(p,[277.5,285.5,301.5,309.5],lo,hi)
    inspect(page(data,5),[801.5],788,970)
if __name__=='__main__':
    run(Path(sys.argv[1]).read_bytes())
