"""Render the equatorial x,y,w section of a saved wound radius-four mouth.

Read-only post-processing. Run with PyVista 0.45 and VTK 9.4 (EGL).
The display scale is applied after integrating the physical transport velocity.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator
import pyvista as pv


BG = "#0b0f17"
FG = "#edf3fa"
SOFT = "#a3b4c7"
GOLD = "#ffc56b"
PINK = "#e470d8"
ICE = "#b0d8e2"
LIMIT = 6.5
DEPTH_RANGE = (-1.2, 2.2)
STRETCH = 2.
CAMERA_AZ = -74.
ANGLES = np.deg2rad(np.linspace(CAMERA_AZ + 55, CAMERA_AZ + 305, 241))
AMP = LinearSegmentedColormap.from_list("factored", ["#4a9dbb", "#233447", "#e79b75"])
MACH = LinearSegmentedColormap.from_list("speed", [
    (0., "#2365c8"), (.22, "#2494d3"), (.42, "#4ad9db"), (.493, "#a9f5dc"),
    (.5, "#ffbd65"), (.59, "#ff824b"), (.78, "#fd466d"), (1., "#eb4ab8")], N=512)
CHECKSUM = "b30bfe22ef6f8133a66d29bda996a8558d6851421fd79eb89a5b6ed582ca8d18"


def read(path):
    return json.loads(path.read_bytes())


class Equator:
    """Six physical charts with distinct one-sided carrier traces on sealed faces."""
    def __init__(self, run):
        sys.path.insert(0, str((run/"pin/software/stage1_solver/tools").resolve()))
        from mouth_r4_fold_order import axes_model, all_low_after
        from mouth_sealed_shape_relax import Meridian
        from mouth_joined_angular_work import bump
        from mouth_wound_carrier import straight_vortex
        from mouth_breathing_mobile_patch import ORDER_INERTIA

        coarse = run/"coarse"
        path = coarse/"state_00008.npz"
        if hashlib.sha256(path.read_bytes()).hexdigest() != CHECKSUM:
            raise ValueError("Checkpoint 8 hash mismatch")
        previous = Path(read(coarse/"invocation.json")["command"][-3])/"coarse"
        original = Path(read(previous/"invocation.json")["command"][-5])/"coarse"
        with np.load(path, allow_pickle=False) as src:
            assert int(src["radius"]) == 4 and int(src["winding"]) == 1
            self.shape = Meridian(4., src["shape_params"], extra=float(src["shape_extra"]))
            self.polar = -.5*float(src["x"][5])
            fields = src["field"]
        self.bump = bump
        self.L = self.shape.length
        grid = axes_model(self.shape, read(original/"endpoint.json")["depth"])
        self.front = self.L * all_low_after(grid.z[1]/self.L, fields[2,grid.ids[1,0]], 0.)
        self.top = grid.z[0][0]
        self.ranges = [(self.top,0.), (0.,self.L), (self.L,DEPTH_RANGE[1])]
        self.grids = {}
        self.samplers = {}
        self.current = next(row["current"]["feed_current"] for row in (
            json.loads(line) for line in (coarse/"stdout").read_text().splitlines() if line.startswith("{"))
            if row.get("iteration")==8 and row["kind"]=="residuals")
        vortex = straight_vortex(1,28.)
        for (layer,side), ids in grid.ids.items():
            # Q1 values at the equator, derivatives recovered within each bank.
            # Equatorial reflection sets physical d/dtheta = 0 there.
            x, z = grid.rr[side],grid.z[layer]
            amp, phase, chi = fields[:,ids[:,-1,:]]
            data = [amp,chi]
            for field in (phase,chi):
                data.extend(np.gradient(field, x,z, edge_order=2))
            nodal = RegularGridInterpolator((x,z), np.stack(data,axis=-1))
            lo,hi = self.ranges[layer]
            qaxis = np.linspace(0.,1.,301)
            waxis = np.unique(np.r_[np.linspace(lo,hi,151),z[(z>=lo)&(z<=hi)]])
            q,w = np.meshgrid(qaxis,waxis,indexing="ij")
            b,bp = self.shape.radius(w)
            if layer != 1:
                bp = np.zeros_like(w)
            h,hp = bump(w,self.L)
            d,dp = self.polar*h,self.polar*hp
            B = b+d
            if side:
                r = B+(LIMIT-B)*q
                xi = (r-B)/(28.-B)
                rx = 28.-B
                rw = (bp+dp)*(1.-xi)
            else:
                r = q*B
                xi = q.copy()
                for _ in range(4):
                    xi -= (b*xi+d*xi**3-r)/(b+3*d*xi**2)
                rx = b+3*d*xi**2
                rw = bp*xi+dp*xi**3
            a,c,px,pw,cx,cw = nodal((np.clip(xi,0.,1.),w)).transpose(2,0,1)
            pr,cr = px/rx,cx/rx
            pw,cw = pw-pr*rw,cw-cr*rw
            n = (vortex(r)[0]*a)**2
            coeff = ORDER_INERTIA*(pr*cr+pw*cw)/np.maximum(n+ORDER_INERTIA*(cr**2+cw**2),1.e-25)
            vr,vw = pr-coeff*cr,pw-coeff*cw
            # M=1 is well away from the axis. Only its supercritical sign
            # matters at the singular mathematical line r=0.
            mach = np.sqrt(vr**2+vw**2+1./np.maximum(r,1.e-8)**2)/np.maximum(n,1.e-10)**2
            vals = np.stack([vr,vw,a,c,mach],axis=-1)
            self.samplers[layer,side] = RegularGridInterpolator((qaxis,waxis),vals)
            self.grids[layer,side] = (r,w,a,c,mach)
        self.w_axis = np.linspace(0,self.L,2001)
        self.b_axis = self.shape.radius(self.w_axis)[0]+self.polar*bump(self.w_axis,self.L)[0]

    def wall(self,w):
        return np.interp(w,self.w_axis,self.b_axis)

    def sample(self,r,w,layer,side):
        lo,hi = self.ranges[layer]
        wc = np.clip(w,lo,hi)
        b = self.wall(wc)
        q = (r-b)/(LIMIT-b) if side else r/b
        return self.samplers[layer,side]((np.clip(q,0.,1.),wc))

    def trace(self,seed,step=.018):
        # Parametrize by physical meridional arclength. Angular advance is
        # (v_phi / r)/|u_meridional|; recover local azimuth before projecting.
        start = np.array([seed,-.6,0.])
        out = []
        for layer in range(3):
            lo,hi = self.ranges[layer]
            def deriv(t,y):
                r,w,_ = y
                side = int(layer != 1 and r>self.wall(w))
                ur,uw = self.sample(r,w,layer,side)[:2]
                u = max(1.e-12,np.hypot(ur,uw))
                return (ur/u,uw/u,1/(r*r*u))
            def end(t,y): return y[1]-hi
            def outer(t,y): return LIMIT-y[0]
            def axis(t,y): return y[0]-.025
            def lateral(t,y): return self.wall(y[1])-y[0] if layer==1 else 1.
            def upstream(t,y): return y[1]-lo+1.e-5
            events = [end,outer,axis,lateral,upstream]
            for ev in events: ev.terminal = True
            sol = solve_ivp(deriv,(0.,26.),start,events=events,max_step=step,
                            rtol=2.e-6,atol=2.e-8,dense_output=True)
            if not sol.success:
                raise ValueError(sol.message)
            u = np.linspace(0,sol.t[-1],max(2,int(sol.t[-1]/.009)+1,int(np.ptp(sol.y[2])/.019)+1))
            r,w,phi = sol.sol(u)
            sides = (r>self.wall(w)) if layer!=1 else np.zeros(len(r),bool)
            m = np.empty_like(r)
            for side in (0,1):
                take = sides==side
                if np.any(take):
                    m[take]=self.sample(r[take],w[take],layer,side)[:,4]
            out.append(np.stack([r,w,phi,m],axis=1))
            if not len(sol.t_events[0]) or (layer==0 and r[-1]>=self.shape.neck):
                break
            start=sol.y[:,-1]
        return np.concatenate(out)


def xyz(r,phi,w):
    x,y,z=np.broadcast_arrays(r*np.cos(phi),r*np.sin(phi),-STRETCH*w)
    return np.stack([x,y,z],axis=-1)


def skin(r,w):
    return pv.StructuredGrid(*np.moveaxis(xyz(r[:,None],ANGLES,w[:,None]),2,0))


def polylines(grid):
    sections = {k:[] for k in ("sonic","order")}
    fig,ax = plt.subplots()
    for r,w,a,c,m in grid.grids.values():
        for key,field,level in (("sonic",np.minimum(m,10.),1.),("order",c,.5)):
            if field.min()<level<field.max():
                lines=ax.contour(r,w,field,levels=[level])
                sections[key].extend(line for line in lines.allsegs[0] if len(line)>2)
    plt.close(fig)
    return sections


def curve(plot,points,radius,color=None,scalars=None):
    if len(points)<2: return
    keep=np.r_[True,np.linalg.norm(np.diff(points,axis=0),axis=1)>1.e-9]
    if keep.sum()<2: return
    obj=pv.lines_from_points(points[keep])
    # Share vertices among consecutive segments so tube joints are continuous.
    obj.lines=np.r_[keep.sum(),np.arange(keep.sum())]
    if scalars is not None:
        obj["Mach"]=np.minimum(scalars[keep],2.)
    mesh=obj.tube(radius=radius,n_sides=10)
    opts = dict(scalars="Mach",cmap=MACH,clim=(0,2),show_scalar_bar=False) if scalars is not None else dict(color=color)
    plot.add_mesh(mesh,smooth_shading=True,specular=.30,ambient=.52,diffuse=.59,**opts)


def trace_segments(path,phi0):
    r,w,p,m = path.T
    angle=p+phi0
    # Insert exact cut-plane intersections before separating visible strips.
    cuts = []
    for edge in (ANGLES[0],ANGLES[-1]):
        k=np.arange(np.ceil((angle[0]-edge)/(2*np.pi)),np.floor((angle[-1]-edge)/(2*np.pi))+1)
        cuts.extend(edge+k*2*np.pi)
    a=np.unique(np.r_[angle,cuts])
    data=np.array([np.interp(a,angle,v) for v in (r,w,m)]).T
    inside=((.5*(a[1:]+a[:-1])-ANGLES[0])%(2*np.pi))<np.deg2rad(250.)
    boundaries=np.where(np.diff(np.r_[False,inside,False].astype(int)))[0].reshape(-1,2)
    for i,j in boundaries:
        q=data[i:j+1]
        yield xyz(q[:,0],a[i:j+1],q[:,1]),q[:,2]


def render_volume(grid, sections, paths, amp_lim):
    plot=pv.Plotter(off_screen=True,window_size=(1730,1150),lighting="none")
    plot.set_background(BG)
    plot.enable_depth_peeling(60,0.)
    plot.enable_ssao(radius=.65,bias=.012,kernel_size=64,blur=True)
    for pos,intensity in [((4,-8,13),.8),((-8,-3,5),.44),((1,7,4),.54)]:
        plot.add_light(pv.Light(position=pos,focal_point=(0,0,-.8),intensity=intensity))
    for r,w,a,c,m in grid.grids.values():
        for angle in (ANGLES[0],ANGLES[-1]):
            pos=xyz(r,angle,w)
            mesh=pv.StructuredGrid(*np.moveaxis(pos,2,0))
            mesh["Amplitude"]=a.ravel(order="F")
            plot.add_mesh(mesh,scalars="Amplitude",cmap=AMP,clim=(1-amp_lim,1+amp_lim),
                          opacity=.40,lighting=False,show_scalar_bar=False)
    for name,color,alpha in (("order",GOLD,.35),("sonic",PINK,.25)):
        for line in sections[name]:
            r,w=line.T
            plot.add_mesh(skin(r,w),color=color,opacity=alpha,smooth_shading=True,
                          specular=.29,specular_power=26,ambient=.52)
            for angle in (ANGLES[0],ANGLES[-1]):
                curve(plot,xyz(r,angle,w),.014,color)
    w=np.linspace(0,grid.L,101)
    r=grid.wall(w)
    plot.add_mesh(skin(r,w),color="#adced6",opacity=.085,smooth_shading=True,specular=.75)
    for angle in np.linspace(ANGLES[0],ANGLES[-1],17):
        curve(plot,xyz(r,angle,w),.009,"#7099ab")
    for depth in (0.,grid.L/2,grid.L):
        curve(plot,xyz(grid.wall(depth),ANGLES,depth),.017,ICE)
    seed_points=[]
    for p_idx,path in enumerate(paths):
        for angle in np.deg2rad([0.,120.,240.])+p_idx*.46:
            for part,speed in trace_segments(path,angle):
                curve(plot,part,.043 if p_idx==0 else .048,scalars=speed)
            for level in (.19,1.48):
                ix=np.argmin(abs(path[:,1]-level))
                phi=angle+path[ix,2]
                if .10 < ((phi-ANGLES[0])%(2*np.pi)) < np.deg2rad(250.)-.10:
                    segment=path[ix-1:ix+2]
                    pts=xyz(segment[:,0],segment[:,2]+angle,segment[:,1])
                    color=MACH(np.clip(path[ix,3]/2.,0.,1.))[:3]
                    plot.add_mesh(pv.Cone(center=pts[1],direction=pts[2]-pts[0],height=.25,
                                          radius=.092,resolution=24),color=color,ambient=.56)
            if ((angle-ANGLES[0])%(2*np.pi))<np.deg2rad(250.):
                initial=xyz(path[0,0],angle,path[0,1])
                seed_points.append(initial)
                plot.add_mesh(pv.Sphere(radius=.071,center=initial),color="#c9f5f2",ambient=.75)
    camera=np.deg2rad(CAMERA_AZ)
    focus=np.array([0.,0.,-1.02])
    plot.camera_position=[focus+np.array([22*np.cos(camera),22*np.sin(camera),8.3]),focus,[0,0,1]]
    plot.enable_parallel_projection()
    plot.camera.parallel_scale=5.52
    img=plot.screenshot(return_img=True)
    def project(point):
        plot.renderer.SetWorldPoint(*point,1.)
        plot.renderer.WorldToDisplay()
        x,y,_=plot.renderer.GetDisplayPoint()
        return round(x),round(img.shape[0]-y)
    seed=min((project(point) for point in seed_points),key=lambda pair:pair[0])
    plot.close()
    picture=Image.fromarray(img[:,:,:3])
    draw=ImageDraw.Draw(picture)
    label(draw,(65,66),"Feeding brane",31,FG,"Bold")
    label(draw,(65,110),"Ring seeds at w = −0.60",23,SOFT)
    draw.line([(65,148),(seed[0]-90,148),(seed[0]-7,seed[1]-6)],fill="#758a99",width=2)
    label(draw,(1345,997),"Receiving bulk",29,FG,"Bold")
    label(draw,(1345,1039),"Flow continues to w = 2.20",21,SOFT)
    return picture


def inset(grid, sections, paths, span):
    from matplotlib.ticker import MultipleLocator
    fig=plt.figure(figsize=(5.6,3.65),dpi=106,facecolor=BG)
    ax=fig.add_axes([.115,.16,.85,.78],facecolor=BG)
    for r,w,a,c,m in grid.grids.values():
        ax.pcolormesh(r,w,a,cmap=AMP,norm=Normalize(1-span,1+span),shading="gouraud",rasterized=True)
    for path,style in zip(paths,("-","--")):
        ax.plot(path[:,0],path[:,1],color="#bbfcf5",lw=1.,ls=style)
        anchor=np.flatnonzero(path[:,1]>.04)
        if len(anchor):
            k=anchor[0]
            end=min(len(path)-1,k+max(3,len(path)//30))
            ax.annotate("",xy=path[end,:2],xytext=path[k,:2],
                        arrowprops=dict(arrowstyle="-|>",lw=1.,color="#c9fff9",mutation_scale=10))
    for name,col in (("sonic",PINK),("order",GOLD)):
        for line in sections[name]:
            ax.plot(*line.T,color=col,lw=1.6)
    ax.plot(grid.b_axis,grid.w_axis,lw=1.,color=ICE)
    ax.set(xlim=(0,LIMIT),ylim=(DEPTH_RANGE[1],DEPTH_RANGE[0]),xlabel="Radius  r",ylabel="Depth  w")
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.yaxis.set_major_locator(MultipleLocator(1))
    ax.tick_params(colors=SOFT,labelsize=10,length=3)
    for obj in (ax.xaxis.label,ax.yaxis.label): obj.set_color(SOFT)
    for s in ax.spines.values(): s.set_color("#425066")
    fig.canvas.draw()
    image=Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy())
    plt.close(fig)
    return image


def label(draw,xy,text,size=26,color=FG,weight="Regular"):
    font=ImageFont.truetype(f"/usr/share/fonts/truetype/lato/Lato-{weight}.ttf",size)
    draw.text(xy,text,font=font,fill=color,anchor="lt")


def bar(im,draw,x,y,width,cmap,labels):
    strip=(255*cmap(np.linspace(0,1,width))[:,:3]).astype(np.uint8)
    im.paste(Image.fromarray(np.repeat(strip[None,:,:],13,axis=0)),(x,y))
    for fraction,text in labels:
        shift=0 if fraction==0 else (20 if fraction==1 else 12)
        label(draw,(round(x+fraction*width)-shift,y+25),text,21,SOFT)


def compose(grid,volume,detail,span,output):
    im=Image.new("RGB",(2400,1500),BG)
    draw=ImageDraw.Draw(im)
    label(draw,(70,47),"RADIUS 4   /   CHECKPOINT 08",25,"#85cee0","Bold")
    label(draw,(66,92),"Inside the draining mouth",71,FG,"Heavy")
    label(draw,(70,184),"Equatorial section through the vortex  ·  two brane coordinates and depth into the bulk",30,SOFT)
    draw.line((70,246,2330,246),fill="#324052",width=2)
    im.paste(volume,(16,254))
    draw.line((1757,283,1757,1348),fill="#2c394c",width=2)
    x=1800
    label(draw,(x,287),"Meridional section",36,FG,"Bold")
    label(draw,(x,338),"Along the flow, with swirl projected out",24,SOFT)
    im.paste(detail.resize((555,362),Image.Resampling.LANCZOS),(1774,384))
    label(draw,(x,769),"Streamline speed",28,FG,"Bold")
    label(draw,(x,812),"Mach number including swirl",22,SOFT)
    bar(im,draw,x,859,490,MACH,[(0,"0"),(.5,"1"),(1,"2+")])
    label(draw,(x,945),"Cut-face amplitude",28,FG,"Bold")
    label(draw,(x,989),"Carrier amplitude / straight-vortex amplitude",21,SOFT)
    bar(im,draw,x,1036,490,AMP,[(0,f"{1-span:.3f}"),(.5,"1.000"),(1,f"{1+span:.3f}")])
    for y,color,name in [(1142,PINK,"Sonic surface   M = 1"),(1205,GOLD,"Order boundary   χ = 0.5"),(1268,ICE,"Modeled throat wall")]:
        draw.line((x,y+12,x+45,y+12),fill=color,width=5)
        label(draw,(x+66,y),name,25,FG)
    draw.line((70,1360,2330,1360),fill="#324052",width=2)
    label(draw,(70,1393),f"Entrance  {grid.shape.neck:.4f}     Exit  {grid.shape.exit:.4f}     Depth  {grid.L:.4f}     Inward current  {grid.current:.3f}",31,FG,"Bold")
    label(draw,(70,1446),"110° front cutaway   ·   2.0× depth stretch in 3D   ·   Saved fields begin at w = −1.00",24,SOFT)
    label(draw,(1800,1394),"Entire shaft reaches χ = 0",24,SOFT)
    label(draw,(1800,1434),f"from w = {grid.front:.4f} to the exit",25,FG,"Bold")
    im.save(output)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    grid=Equator(args.run)
    sections=polylines(grid)
    paths=[grid.trace(seed) for seed in (2.50,5.25)]
    for path in paths:
        print("seed, exit r, endpoint [r,w], turns, Mach span",path[0,0],
              np.interp(grid.L,path[:,1],path[:,0]),path[-1,:2],path[-1,2]/(2*np.pi),
              [min(path[:,3]),max(path[:,3])],flush=True)
        if path[-1,1]<=grid.L:
            raise ArithmeticError("Seed did not reach the downstream domain")
    for path in paths:
        check=grid.trace(path[0,0],step=.009)
        if np.linalg.norm(path[-1,:2]-check[-1,:2])>.025 or abs(path[-1,2]-check[-1,2])>.09:
            raise ArithmeticError("Streamline changes visibly under step refinement")
    print("Current, front, depth, amplitude extrema by bank:",grid.current,grid.front,grid.L,
          [(v[2].min(),v[2].max()) for v in grid.grids.values()],flush=True)
    span=.012
    volume=render_volume(grid,sections,paths,span)
    detail=inset(grid,sections,paths,span)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    compose(grid,volume,detail,span,args.output)


if __name__=="__main__":
    main()
