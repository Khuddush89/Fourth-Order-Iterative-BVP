"""Generate local GitHub-safe GIFs and their static, publication-quality alternatives.

No remote image services or scripts are required. Frame parameters and computed
arrays are exported in data/processed/motion_data.npz. Animation is parameter or
iteration progression, never physical time evolution.
"""
from pathlib import Path
from html import escape
import io
import json
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from .green_function import green
from .solver import solve_nystrom, psi

ROOT = Path(__file__).resolve().parents[2]
NAVY, CYAN, VIOLET, AMBER = '#0b1428', '#087f91', '#7857c9', '#cf7520'


def font(size, bold=False):
    # Matplotlib bundles these fonts, so rendering has no OS font dependency.
    return ImageFont.truetype(str(Path(matplotlib.get_data_path())/'fonts/ttf'/
                                ('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf')), size)


def gif(frames, path, duration):
    path.parent.mkdir(parents=True, exist_ok=True)
    buffer = io.BytesIO()
    frames[0].save(buffer, format="GIF", save_all=True, append_images=frames[1:], duration=duration,
                   loop=0, optimize=True, disposal=2)
    path.write_bytes(buffer.getvalue())
    with Image.open(path) as check:
        assert check.n_frames > 1
        for index in range(check.n_frames):
            check.seek(index)
            check.load()


def banner():
    width, height = 1440, 440
    yy, xx = np.mgrid[0:height, 0:width]
    a = np.exp(-((xx-1180)**2/(2*420**2)+(yy-90)**2/(2*200**2)))
    b = np.exp(-((xx-180)**2/(2*600**2)+(yy-500)**2/(2*330**2)))
    rgb = np.empty((height,width,3), dtype=np.uint8)
    for i,(base,aa,bb) in enumerate([(9,18,7),(18,28,17),(35,58,24)]):
        rgb[:,:,i]=base+aa*a+bb*b
    base = Image.fromarray(rgb)
    d = ImageDraw.Draw(base)
    d.rounded_rectangle((45,36,433,73),radius=15,fill='#15374b')
    d.text((64,44),'COMPUTATIONAL RESEARCH  /  01',font=font(17,True),fill='#7de3e1')
    d.text((52,103),'Fourth-order',font=font(59,True),fill='#f3f6fc')
    d.text((52,173),'iterative BVPs',font=font(59,True),fill='#f3f6fc')
    d.text((54,264),'State-dependent arguments. Explicit Green kernels.',font=font(22),fill='#bdcbdf')
    d.text((54,386),'MAHAMMAD KHUDDUSH',font=font(17,True),fill='#a8bbd2')
    d.text((970,385),'MATHEMATICS  ×  COMPUTATION',font=font(17),fill='#a8bbd2')
    # Actual kernel sections, normalized only for the header illustration.
    x=np.linspace(0,1,220)
    for s,col in zip([.2,.4,.6,.8,1.],['#436078','#4e7293','#6382b7','#8a99d0','#61d7d4']):
        y=green(x,s,1.,2.)/.1
        points=[(990+xx*380,307-yy*220) for xx,yy in zip(x,y)]
        d.line(points,fill=col,width=3)
    d.text((1000,324),'G(z,s) · (ℓ₁,ℓ₂) = (1,2)',font=font(19),fill='#a8bbd2')
    phrase='Green kernel  →  Fixed point  →  Verified computation'
    frames=[]
    for i in range(40):
        frame=base.copy(); draw=ImageDraw.Draw(frame)
        count=min(len(phrase),int(i/29*len(phrase)))
        draw.text((54,320),phrase[:count],font=font(23),fill='#69e0d5')
        if i<30:
            right=54+draw.textlength(phrase[:count],font=font(23))
            draw.rectangle((right+5,322,right+7,347),fill='#9ca1ff')
        frames.append(frame)
    gif(frames,ROOT/'assets/banners/header.gif',[90]*39+[2200])
    frames[-1].save(ROOT/'assets/banners/header.png')
    # Thin scalable gradient divider, with no animation or external dependencies.
    (ROOT/'assets/banners/divider.svg').write_text('<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="5" viewBox="0 0 1200 5"><defs><linearGradient id="g"><stop stop-color="#09a4aa"/><stop offset=".5" stop-color="#8272dc"/><stop offset="1" stop-color="#e6a260"/></linearGradient></defs><rect width="1200" height="5" rx="2.5" fill="url(#g)"/></svg>')
    badges=[('python','Python','3.12','#316c9e'),('status','Research','revision companion','#6550a1'),
            ('license','License','MIT','#087f72'),('doi','DOI','not assigned','#80612f'),
            ('data','Data','computational','#226e87'),('version','Companion','v1.0.0','#55548a')]
    for name,label,value,color in badges:
        left=8*len(label)+22; right=8*len(value)+22; width=left+right
        svg=f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="28" role="img" aria-label="{label}: {value}"><title>{label}: {value}</title><rect width="{width}" height="28" rx="5" fill="{color}"/><path d="M5 0H{left}V28H5Q0 28 0 23V5Q0 0 5 0" fill="#263346"/><g fill="white" font-family="DejaVu Sans,Arial,sans-serif" font-size="12" text-anchor="middle"><text x="{left/2}" y="18">{escape(label)}</text><text x="{left+right/2}" y="18">{escape(value)}</text></g></svg>'''
        (ROOT/f'assets/icons/{name}.svg').write_text(svg)


def workflow():
    steps=[('01','MODEL','Fourth-order beam + projected feedback'),
           ('02','ANALYSIS','Green factorization + fixed-point bounds'),
           ('03','DISCRETIZATION','Trapezoidal Nyström + interpolation'),
           ('04','COMPUTATION','Picard iterates + parameter studies'),
           ('05','VALIDATION','Collocation + mesh + boundary checks'),
           ('06','RESULTS','Reproducible tables, figures and data')]
    # Snake path: three stages across, then three stages back.
    positions=[(34,75),(442,75),(850,75),(850,236),(442,236),(34,236)]
    def draw(active):
        im=Image.new('RGB',(1280,418),'#f5f8fc'); d=ImageDraw.Draw(im)
        d.text((35,23),'FROM OPERATOR TO VERIFIED COMPUTATION',font=font(22,True),fill=NAVY)
        for idx,((num,title,detail),(x,y)) in enumerate(zip(steps,positions)):
            color='#168a9a' if idx==active else '#d6e0ee'
            d.rounded_rectangle((x,y,x+374,y+124),radius=14,fill='white',outline=color,width=3 if idx==active else 1)
            d.text((x+18,y+15),num,font=font(18,True),fill=CYAN)
            d.text((x+60,y+16),title,font=font(19,True),fill=NAVY)
            # Compact subtitle on two lines for legibility.
            words=detail.split(' + ')
            for j,line in enumerate(words):
                d.text((x+18,y+58+j*24),line,font=font(15),fill='#4c5e76')
        for text,pos in [('→',(415,119)),('→',(823,119)),('↓',(1020,201)),('←',(823,280)),('←',(415,280))]:
            d.text(pos,text,font=font(23,True),fill='#60748e')
        d.text((36,386),'Workflow animation describes stages; it does not measure runtime or progress.',font=font(14),fill='#52657a')
        return im
    frames=[draw(i) for i in range(6)]
    gif(frames,ROOT/'assets/animations/workflow.gif',1050)
    draw(-1).save(ROOT/'assets/animations/workflow.png')


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':NAVY,'text.color':NAVY,
                         'axes.edgecolor':'#b1bdcc','axes.grid':True,
                         'grid.color':'#dce4ed','grid.alpha':.8,
                         'figure.facecolor':'white','axes.facecolor':'#f8fafd',
                         'legend.frameon':False,'lines.linewidth':2.3})


def frame_image(fig):
    fig.canvas.draw()
    return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy())


def save_static(fig,name):
    for ext in ['png','pdf','svg']:
        fig.savefig(ROOT/f'figures/static/{name}.{ext}',dpi=400,bbox_inches='tight')


def scientific_motion():
    style()
    x=np.linspace(0,1,401)
    sol=solve_nystrom(1.,2.,10.,N=400,tol=1e-13,keep_iterates=True)
    steps=sol.iterates
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.8,4.1),layout='constrained')
    ax.plot(x,sol.u,ls='--',color='#6c778b',lw=1.7,label='Final discrete iterate')
    current,=ax.plot([],[],color=CYAN,label='Current discrete iterate')
    ax.set(xlim=(0,1),ylim=(-.01,.385),xlabel='$z$',ylabel='$U^n(z)$',title='A. Picard approximation')
    ax.legend(loc='upper left')
    hx=np.arange(1,len(sol.history)+1)
    bx.semilogy(hx,sol.history,color='#d9dfe8',lw=1.5)
    trace,=bx.semilogy([],[],color=VIOLET,marker='o',ms=4,label='Successive increment')
    bx.axhline(1e-13,color=AMBER,ls=':',lw=1.5,label='Stopping tolerance')
    bx.set(xlim=(1,len(sol.history)),ylim=(1e-15,1),xlabel='Iteration n',ylabel=r'$\|U^n-U^{n-1}\|_\infty$',title='B. Measured increments')
    bx.legend(loc='upper right',fontsize=8)
    title=fig.suptitle('Picard iteration · λ = 10 · N = 400',fontsize=13,fontweight='bold')
    frames=[]
    for i in range(len(steps)):
        current.set_data(x,steps[i]); trace.set_data(hx[:i],sol.history[:i])
        title.set_text(f'Picard iteration · λ = 10 · N = 400 · n = {i}')
        frames.append(frame_image(fig))
    gif(frames,ROOT/'figures/animated/picard.gif',[650]*(len(frames)-1)+[2300])
    save_static(fig,'picard_snapshot'); plt.close(fig)

    # Sweep the actual load parameter, keeping the spatial and vertical scales fixed.
    loads=np.linspace(.5,40,60)
    curves=[]; feedback=[]; sensing=[]
    for load in loads:
        s=solve_nystrom(1.,2.,float(load),N=400,tol=1e-12,maxit=5000)
        u=s(x); curves.append(u); feedback.append(s.iterate2(x)); sensing.append(psi(u))
    curves=np.array(curves); feedback=np.array(feedback); sensing=np.array(sensing)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.8,4.1),layout='constrained')
    line,=ax.plot([],[],color=CYAN,label=r'$u_N(z)$')
    nested,=ax.plot([],[],color=VIOLET,ls='--',label=r'$u_N(\psi(u_N(z)))$')
    ax.axhline(1,color=AMBER,ls=':',label='Projection threshold')
    ax.set(xlim=(0,1),ylim=(0,2.5),xlabel='$z$',ylabel='Displacement / feedback',title='A. Equilibrium profiles')
    ax.legend(loc='upper left',fontsize=8)
    sense,=bx.plot([],[],color=VIOLET,label=r'$\psi(u_N(z))$')
    bx.axhline(1,color=AMBER,ls=':',lw=1.5)
    bx.set(xlim=(0,1),ylim=(0,1.08),xlabel='$z$',ylabel='Projected sensing location',title='B. State-dependent sensing')
    bx.legend(loc='lower right',fontsize=9)
    title=fig.suptitle('',fontsize=12,fontweight='bold')
    frames=[]
    for i,load in enumerate(loads):
        line.set_data(x,curves[i]); nested.set_data(x,feedback[i]); sense.set_data(x,sensing[i])
        title.set_text(f'Load sweep · λ = {load:.2f} · N = 400 · parameter change, not physical time')
        frames.append(frame_image(fig))
    gif(frames,ROOT/'figures/animated/load_sweep.gif',[130]*59+[1800])
    save_static(fig,'load_sweep_snapshot');plt.close(fig)

    # Green sections from the closed form, not interpolated frames.
    fig,ax=plt.subplots(figsize=(8.4,4.2),layout='constrained')
    sources=np.linspace(0,1,45)
    kernel_lines=np.array([green(x,s,1.,2.) for s in sources])
    for s in [.2,.4,.6,.8,1.]: ax.plot(x,green(x,s,1.,2.),color='#cbd6e6',lw=1.)
    line,=ax.plot([],[],color=CYAN,lw=3)
    dot,=ax.plot([],[],'o',color=VIOLET)
    ax.set(xlim=(0,1),ylim=(0,.101),xlabel='$z$',ylabel='$G(z,s)$')
    frames=[]
    for i,s in enumerate(sources):
        line.set_data(x,kernel_lines[i]);dot.set_data([s],[green(s,s,1.,2.)])
        ax.set_title(f'Green-kernel sections · source s = {s:.3f} · (ℓ₁, ℓ₂) = (1, 2)',loc='left',fontsize=12)
        frames.append(frame_image(fig))
    gif(frames,ROOT/'figures/animated/green_sections.gif',[110]*44+[1800])
    save_static(fig,'green_sections_snapshot');plt.close(fig)
    np.savez_compressed(ROOT/'data/processed/motion_data.npz',z=x,loads=loads,
                        displacement=curves,feedback=feedback,sensing=sensing,
                        picard_iterates=np.array(steps),picard_increments=sol.history,
                        sources=sources,kernel_sections=kernel_lines)


def overview():
    style()
    result=json.loads((ROOT/'results/results.json').read_text())
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    x=np.linspace(0,1,401)
    for s,col in zip([.2,.4,.6,.8,1.],['#b0c9e1','#6b9dc4','#297f9f','#665fba','#a85f91']):
        axes[0,0].plot(x,green(x,s,1.,2.),label=f's = {s:g}',color=col)
    axes[0,0].set(title='01  /  Explicit Green kernel',xlabel='$z$',ylabel='$G(z,s)$')
    axes[0,0].legend(ncol=2,fontsize=8)
    for load,col in zip([1,5,10,15,20],['#6ba5b4','#217b93','#6b63b3','#ba7292','#b57d36']):
        solution=solve_nystrom(1.,2.,load,N=400)
        axes[0,1].plot(x,solution(x),label=f'λ = {load}',color=col)
    axes[0,1].set(title='02  /  Load-dependent equilibria',xlabel='$z$',ylabel='$u_N(z)$')
    axes[0,1].legend(fontsize=8)
    for load,col in zip(['0.01','10.0','40.0'],[CYAN,VIOLET,AMBER]):
        h=result['convergence'][load]['errors']
        axes[1,0].semilogy(np.arange(1,len(h)+1),np.maximum(h,1e-17),color=col,label='λ = '+load)
    axes[1,0].set(title='03  /  Discrete Picard increments',xlabel='Iteration',ylabel='Maximum increment',ylim=(1e-16,5))
    axes[1,0].legend(fontsize=8)
    for load,col in zip(['0.01','10.0'],[CYAN,VIOLET]):
        rows=result['mesh'][load]['rows']; norms=result['mesh'][load]['colloc_norm']
        axes[1,1].loglog([r['N'] for r in rows],[r['d_N']/norms for r in rows],color=col,marker='o',ms=4,label='λ = '+load)
    axes[1,1].set(title='04  /  Independent collocation comparison',xlabel='Mesh intervals N',ylabel='Relative sampled discrepancy')
    axes[1,1].legend(fontsize=8)
    fig.suptitle('Fourth-order iterative BVPs | Computational atlas',fontsize=17,fontweight='bold')
    save_static(fig,'research_overview');plt.close(fig)


def main():
    for d in ['assets/banners','assets/animations','assets/icons','figures/static','figures/animated','data/processed']:
        (ROOT/d).mkdir(parents=True,exist_ok=True)
    banner();workflow();scientific_motion();overview()
    print('Generated local header, workflow, scientific GIFs, static alternatives and motion data.')

if __name__=='__main__': main()
