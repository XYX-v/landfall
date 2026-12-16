from PIL import Image, ImageDraw
import math

def draw(size, maskable=False):
    scale = size/512
    img = Image.new('RGBA', (size, size), (10,11,13,255))
    d = ImageDraw.Draw(img)
    def S(v): return v*scale
    # safe zone padding for maskable
    pad = 0.22 if maskable else 0.0
    def P(x,y):
        return (size/2 + (x-256)*scale*(1-2*pad), size/2 + (y-256)*scale*(1-2*pad))
    lines = [
        ((150,150),(190,360),(107,106,99),18),
        ((256,120),(256,380),(243,240,233),20),
        ((362,160),(318,350),(255,90,54),22),
    ]
    for a,b,c,w in lines:
        d.line([P(*a),P(*b)], fill=c, width=max(2,int(S(w)*(1-2*pad))), joint='curve')
    cx,cy = P(318,350)
    r = max(3,int(S(26)*(1-2*pad)))
    d.ellipse([cx-r,cy-r,cx+r,cy+r], fill=(255,90,54,255))
    r2 = int(S(46)*(1-2*pad))
    d.ellipse([cx-r2,cy-r2,cx+r2,cy+r2], outline=(255,90,54,90), width=max(1,int(S(4))))
    # baseline tick
    d.line([P(120,420),P(392,420)], fill=(58,60,62,255), width=max(1,int(S(3))))
    img.save(f'public/icons/icon-{size}.png')
    if maskable:
        img.save('public/icons/icon-maskable-512.png')

draw(192)
draw(512)
draw(512, True)
print('icons written')
