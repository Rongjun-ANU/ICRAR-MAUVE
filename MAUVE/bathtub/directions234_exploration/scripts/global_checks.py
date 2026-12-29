"""Check the regulator, coherence and exponential-disc limits independently."""
from physics import write, product, exp, pi, log, log10, np, brentq, quad

def population():
    def f(x): return 1-x/np.expm1(x)
    def h(x): return x-f(x)
    rows=[]
    for x,b,c in product([.1,1,3,6,12],[0,.5,1.1],[0,-.1]):
        fp=((x-1)*exp(x)+1)/np.expm1(x)**2
        B=h(x)*fp/f(x)/(1-fp)
        assert 0<B<1
        def lz(log_s):
            stage=brentq(lambda v:h(v)-h(x)*exp((b+c-1)*log_s),1e-6,40,xtol=1e-14)
            return log(f(stage))-c*log_s
        diff=(lz(.0001)-lz(-.0001))/.0002
        formula=B*(b-1)+(B-1)*c
        assert abs(diff-formula)<2e-9
        rows.append(dict(stage=x,eff_slope=b,loss_slope=c,B=B,slope=formula,finite_difference=diff))
    write('ideal_sign',rows)
    coherence=[]
    for n in [1,2,4,16]:
        for common in ['efficiency','supply']:
            P=np.ones((n,n)) if common=='supply' else np.eye(n)
            E=.5*(np.ones((n,n)) if common=='efficiency' else np.eye(n))
            H=1/(1+1j)
            C=(-1j*H**2*H.conjugate()*P+1j*H**2*(1-H).conjugate()*E).real
            V=abs(H)**2*P+abs(1-H)**2*E
            assert np.allclose(C,(E-P)/4) and np.allclose(np.diag(C),-.125)
            coherence.append(dict(n=n,coherent=common,local_slope=C[0,0]/V[0,0],
                integrated_cov=C.mean(),integrated_var=V.mean(),integrated_slope=C.mean()/V.mean()))
    write('coherence',coherence)
    rows=[]
    xhalf=brentq(lambda x:quad(lambda r:r*exp(-r),0,x)[0]-.5,.01,10)
    for logd,re,alpha,q,b in product([7.5,7.75,8],[4.104,5.141],[.208,.274],
                                    [.75,1.14,1.53],[.5,1,2]):
        if (re==4.104)!=(alpha==.208): continue
        def fraction(m):
            hstar=re*10**((m-10)*alpha)/xhalf
            rcrit=max(0,hstar*log(10**(m-logd)/(2*pi*hstar**2)))
            return quad(lambda r:r*exp(-r/(hstar*q))/(hstar*q)**2,0,rcrit)[0]
        m=brentq(lambda m:fraction(m)-1/(1+b),5,16)
        u=brentq(lambda x:1-(1+x)*exp(-x)-1/(1+b),0,20)
        pred=10+(logd+log10(2*pi*(re/xhalf)**2)-10+q*u/log(10))/(1-2*alpha)
        assert abs(pred-m)<1e-10
        rows.append(dict(log_threshold=logd,Re10=re,alpha=alpha,q=q,slope_ratio=b,
            high_fraction=fraction(m),logmass_integral=m,logmass_formula=pred))
    write('disc_quadrature',rows)

if __name__=='__main__':
    population()
