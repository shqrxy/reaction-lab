import sys,glob
from PIL import Image
ids=sys.argv[2:];out=sys.argv[1]
ts=['0','0.3','0.55','0.8','1']
W,H=300,190
img=Image.new('RGB',(W*5,H*len(ids)),'white')
for r,i in enumerate(ids):
  for c,t in enumerate(ts):
    im=Image.open(f'/tmp/ui/shots/{i}-{t}.png').convert('RGB');im.thumbnail((W,H));img.paste(im,(c*W,r*H))
img.save(out)
