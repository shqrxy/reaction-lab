cd /tmp/ui && python3 - <<'P'
rx2=open('/tmp/ui/rx2a.js').read();i=rx2.index("const RX2=[")
rx2=rx2[:i]+open('/tmp/ui/rx2t.js').read()+"\n"+rx2[i:]+"\n"+open('/tmp/ui/rx2b.js').read()+"\n"+open('/tmp/ui/rx2c.js').read()+"\n];\n"
t=open('/tmp/ui/watch2.tpl.html').read();e=open('/tmp/ui/engine2.js').read().replace('/*RX2*/',rx2)
m=open('/tmp/ui/mech2d.js').read().replace('/*MECHJSON*/{}',open('/tmp/rd/mech.json').read())
open('/mnt/project-files/reaction-lab/index.html','w').write(t.replace('/*ENGINE*/',e).replace('/*MECH2D*/',m))
P
