"""Rebuild all four vector figures using ReportLab."""
import csv
from reportlab.pdfgen import canvas
from audit import ean13, changes, density
from experiment import ROOT, pairs


OUT = ROOT/"figures"
OUT.mkdir(exist_ok=True)


def example():
    c = canvas.Canvas(str(OUT/"example.pdf"),pagesize=(310,143),invariant=1)
    old,new = map(ean13,("9781938168376","9781938168932"))
    left,last = 71,92
    dx,x0 = 10.7,65
    def at(x):
        return x0+(x-left)*dx
    mixed = "".join(old[i-1] if 83 <= i <= 90 else new[i-1] for i in range(1,96))
    c.setFont("Helvetica",8)
    for y,name,bits in [(110,"Old",old),(87,"Target",new),(64,"Stale band",mixed)]:
        c.setFillGray(0)
        c.drawString(3,y+4,name)
        for i in range(left,last+1):
            if bits[i-1] == "1":
                c.rect(at(i),y,dx,14,fill=1,stroke=0)
        c.setStrokeGray(0.6)
        c.setLineWidth(0.4)
        c.rect(x0,y,(last-left+1)*dx,14,fill=0,stroke=1)
    c.setStrokeGray(0.15)
    c.setLineWidth(0.8)
    c.setDash(2,1.2)
    c.rect(at(83),62,8*dx,18,fill=0,stroke=1)
    c.setDash()
    for y,name,mask in [(44,"Optimal",(74,77,84,87,90)),(27,"Uniform",(74,77,84,88,90))]:
        c.setFillGray(0)
        c.drawString(3,y-2,name)
        c.setStrokeGray(.75)
        c.line(x0,y,at(last+1),y)
        for i in mask:
            c.circle(at(i)+dx/2,y,2.8,fill=1,stroke=0)
    c.setFont("Helvetica",7)
    for i in (71,74,77,80,83,86,89,92):
        c.drawCentredString(at(i)+dx/2,10,str(i))
    c.setFont("Helvetica-Bold",8)
    c.drawString(3,131,"Physical barcode modules 71–92")
    c.showPage()
    c.save()


def phase():
    dataset = [changes(ean13(a),ean13(b)) for group,a,b in pairs() if group=="catalog"]
    c = canvas.Canvas(str(OUT/"phase.pdf"),pagesize=(300,143),invariant=1)
    left,bottom,w,h=41,21,29,18
    c.setFont("Helvetica",8)
    for g in range(8):
        c.drawCentredString(left+(g+.5)*w,bottom-11,str(g))
    c.drawCentredString(left+4*w,1,"Erased strip width g (modules)")
    c.saveState()
    c.translate(9,bottom+2.5*h)
    c.rotate(90)
    c.drawCentredString(0,0,"Required witnesses q")
    c.restoreState()
    for q in range(1,6):
        y=bottom+(q-1)*h
        c.setFillGray(0)
        c.drawRightString(left-6,y+6,str(q))
        for g in range(8):
            count=sum(min(6,len(d))-density(d,g)>=q for d in dataset)
            shade=1-.81*count/len(dataset)
            x=left+g*w
            c.setFillGray(shade)
            c.setStrokeGray(.80)
            c.setLineWidth(.4)
            c.rect(x,y,w,h,fill=1,stroke=1)
            c.setFillGray(0 if shade>.57 else 1)
            c.drawCentredString(x+w/2,y+6,str(count))
    c.setFillGray(0)
    c.setFont("Helvetica-Bold",9)
    c.drawString(left,124,"Certifiable catalogue transitions (out of 406)")
    c.save()


def geometry():
    points = (1,2,3,7,11,15,19,23,27,31,32,33)
    c = canvas.Canvas(str(OUT/"geometry.pdf"), pagesize=(305,100), invariant=1)
    x = [17+24.5*i for i in range(len(points))]
    for first,last in ((0,2),(9,11)):
        c.setFillColorRGB(.81,.88,.91)
        c.roundRect(x[first]-9,56,x[last]-x[first]+18,24,3,fill=1,stroke=0)
    c.setStrokeGray(.44)
    c.line(x[0],63,x[-1],63)
    for coordinate,loc in zip(points,x):
        c.setFillGray(.06)
        c.circle(loc,63,2.4,fill=1,stroke=0)
        c.setFont("Helvetica",8)
        c.drawCentredString(loc,70,str(coordinate))
    c.setFont("Helvetica",8)
    c.drawString(7,87,"Physical position of each changed module")
    for first,last,label in ((0,5,"First six-change window"),(6,11,"Last six-change window")):
        c.setStrokeGray(.16)
        c.line(x[first],46,x[last],46)
        for end in (first,last):
            c.line(x[end],46,x[end],52)
        c.drawCentredString((x[first]+x[last])/2,32,label)
    c.setFillColorRGB(.81,.88,.91)
    c.rect(55,10,12,8,fill=1,stroke=0)
    c.setFillGray(.12)
    c.drawString(72,10,"Two strips attaining the global maximum")
    c.save()


def budget():
    with (ROOT/"results"/"fragment_masks.csv").open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["group"]=="catalog" and r["q"]=="2"]
    max_probes = max(int(r["minimum"]) for r in rows if r["minimum"])
    xmax = 4*((max_probes+3)//4)
    c = canvas.Canvas(str(OUT/"budget.pdf"),pagesize=(305,160),invariant=1)
    def x(j):
        return 32+261*j/xmax
    def y(n):
        return 27+89*n/406
    c.setFont("Helvetica",8)
    c.setFillGray(.1)
    c.drawString(32,128,"Certifiable catalogue transitions")
    for n in (0,100,200,300,400):
        c.setStrokeGray(.83)
        c.setLineWidth(.4)
        c.line(x(0),y(n),x(xmax),y(n))
        c.drawRightString(x(0)-4,y(n)-2,str(n))
    for j in range(0,xmax+1,4):
        c.drawCentredString(x(j),15,str(j))
    c.drawCentredString((x(0)+x(xmax))/2,2,"Maximum number of probes")
    c.setStrokeGray(.4)
    c.setDash(1,1.8)
    c.line(x(8),y(0),x(8),y(406))
    styles=[(1,6,(.08,.22,.32),[]),(2,3,(.55,.22,.07),[5,2]),(6,1,(.16,.37,.27),[2,1.5])]
    for idx,(t,g,color,dashes) in enumerate(styles):
        costs = [int(r["minimum"]) for r in rows if r["strips"]==str(t) and r["minimum"]]
        c.setStrokeColorRGB(*color)
        c.setLineWidth(1.35)
        c.setDash(dashes)
        path=c.beginPath()
        path.moveTo(x(0),y(0))
        total=0
        for j in range(1,xmax+1):
            path.lineTo(x(j),y(total))
            total+=costs.count(j)
            path.lineTo(x(j),y(total))
        c.drawPath(path)
        left=32+87*idx
        c.line(left,147,left+15,147)
        c.setFillGray(.1)
        c.drawString(left+19,144,f"{t} x {g} modules")
    c.save()


if __name__ == "__main__":
    example()
    geometry()
    phase()
    budget()



