"""Maré sólida elástica de graus 2 e 3. Posições geocêntricas aproximadas."""
from datetime import date
import numpy as np
from motor import rotate, NORM

def deslocamento(day,t,station):
    d=(day-date(2000,1,1)).days-.5+(t-15)/86400
    T=d+66.184/86400
    theta=np.radians(280.46061837+360.98564736629*d)
    eps=np.radians(23.4393-.000000356*T)
    s,c=np.sin,np.cos
    def axes(l,b):
        return rotate(np.column_stack([c(l)*c(b),s(l)*c(b)*c(eps)-s(b)*s(eps),
                                       s(l)*c(b)*s(eps)+s(b)*c(eps)]),-theta)
    g=np.radians(357.529+.98560028*T)
    solar=axes(np.radians(280.459+.98564736*T+1.915*s(g)+.020*s(2*g)),0.)
    rs=149597870700*(1.00014-.01671*c(g)-.00014*c(2*g))
    L=np.radians(218.31645+13.17639648*T)
    M=np.radians(134.9634+13.06499295*T)
    F=np.radians(93.2721+13.22935024*T)
    D=np.radians(297.8502+12.19074912*T)
    lon=L+np.radians(6.289*s(M)+1.274*s(2*D-M)+.658*s(2*D)+.214*s(2*M)
                     -.186*s(g)-.114*s(2*F)+.059*s(2*D-2*M)+.057*s(2*D-g-M))
    lat=np.radians(5.128*s(F)+.280*s(M+F)+.277*s(M-F)+.173*s(2*D-F)
                   +.055*s(2*D+F-M)+.046*s(2*D-F-M))
    moon=axes(lon,lat)
    rm=1000*(385000.56-20905*c(M)-3699*c(2*D-M)-2956*c(2*D)-570*c(2*M)
             +246*c(2*M-2*D)-205*c(g-2*D)-171*c(M+2*D))
    up=station/NORM(station)
    r=6378137.
    p=(3*up[2]**2-1)/2
    offsets=np.zeros_like(solar)
    for body,dist,ratio in [(solar,rs,332946.0487),(moon,rm,.0123000371)]:
        a=body@up
        tangent=body-a[:,None]*up
        k=ratio*r*(r/dist)**3
        radial=(.6078-.0006*p)*(3*a*a-1)/2+.292*(r/dist)*(5*a**3-3*a)/2
        horizontal=3*(.0847+.0002*p)*a+.015*(r/dist)*(15*a*a-3)/2
        offsets+=k[:,None]*(radial[:,None]*up+horizontal[:,None]*tangent)
    return offsets
