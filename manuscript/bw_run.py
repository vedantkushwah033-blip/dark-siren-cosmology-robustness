"""Run an existing figure script with a grayscale palette, writing figures into manuscript/figures_bw/ (never overwriting originals).
usage: bw_run.py SCRIPT [args...]   (run from the directory the script expects)"""
import sys,os,runpy,colorsys,matplotlib; matplotlib.use('Agg')
import matplotlib.colors as mc, matplotlib.figure as mf
OUT=os.path.abspath(os.path.join(os.path.dirname(__file__),'figures_bw')); orig=mc.to_rgba
def gray(c,alpha=None):
    r,g,b,a=orig(c,alpha)
    if abs(r-g)<1e-6 and abs(g-b)<1e-6: return (r,g,b,a)
    y=0.2126*r+0.7152*g+0.0722*b; y=min(0.55,max(0.15,y*0.8))   # mid-dark grays; series also differ by marker / line style
    return (y,y,y,a)
mc.to_rgba=gray
_s=mf.Figure.savefig
def sv(self,fname,*a,**k): return _s(self,os.path.join(OUT,os.path.basename(str(fname))),*a,**k)
mf.Figure.savefig=sv
sys.argv=sys.argv[1:]; runpy.run_path(sys.argv[0],run_name='__main__')
