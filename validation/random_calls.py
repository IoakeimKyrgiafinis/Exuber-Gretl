"""Calls the package with random data and random options and checks that every
call ends with a result or with a message from the package, never with a raw
gretl error. The package must be installed. Usage:
    python3 random_calls.py SEED NUMBER [path of gretlcli]
"""
import random,subprocess,sys,re,os,collections
from concurrent.futures import ThreadPoolExecutor
seed=int(sys.argv[1]); N=int(sys.argv[2]); g=sys.argv[3] if len(sys.argv) > 3 else "gretlcli"; import tempfile; OUT=tempfile.mkdtemp()
R=random.Random(seed)
C=R.choice
def opt(d):
    ks=[k for k in d if R.random()<0.45]
    return "_("+", ".join([f"{k} = {C(d[k])}" for k in ks]+["draws = %d"%C([19,30,49])])+")" if 'draws' not in d else ""
def data():
    T=C([12,15,18,25,40,60,110,150]); 
    kind=C(["ts","ts","ts","ts","panel","panel"])
    s=["set verbose off","include exuber.gfn"]
    gens=["100+cum(normal())","exp(cum(0.01+0.05*normal()))","floor(cum(uniform()>0.8)+1)","cum(normal())","1e8+cum(normal())","1e-8*cum(normal())","(time<%d) ? 7 : 7+cum(normal())"%(T//2),"(time>%d) ? 3 : cum(normal())"%(T//2),"(time==%d) ? 1e7 : normal()"%(T//2),"normal()","5","-exp(0.2*time)","(uniform()>0.5)","exp(0.4*time)*(1+0.1*normal())","log(uniform())","100*1.01^time","sin(time)"]
    if kind=="ts":
        s.append(f"nulldata {T} --preserve")
        s.append(C(["setobs 12 1990:01","setobs 4 1990:1","setobs 1 1900","setobs 5 2020-01-06","setobs 7 2020-01-06","setobs 1 1 --time-series","setobs 24 1:01","setobs 52 2020-01-06"]))
        s.append(f"set seed {R.randint(1,10**6)}")
        n=C([1,1,2,3])
        for i in range(n):
            s.append(f"series v{i} = {C(gens)}")
            if R.random()<.15: s.append(f"smpl 1 {R.randint(1,4)}\nv{i} = NA\nsmpl full")
            if R.random()<.04: s.append(f"smpl {T//2} {T//2}\nv{i} = NA\nsmpl full")
        s.append("list L = "+" ".join(f"v{i}" for i in range(n)))
        if R.random()<.2: s.append(f"smpl {R.randint(1,max(1,T//4))} {T}")
    else:
        N=C([2,3,5]); s.append(f"nulldata {N*T} --preserve"); s.append(f"setobs {T} 1:1 --stacked-time-series")
        if R.random()<.6: s.append(C(["setobs 4 1990:1 --panel-time","setobs 1 1950 --panel-time","setobs 12 1990:01 --panel-time"]))
        s.append(f"set seed {R.randint(1,10**6)}"); s.append(f"series v0 = {C(gens)}"); s.append("series v1 = 5+cum(normal())"); n=1
        s.append("list L = v0")
        if R.random()<.3: s.append("series who = $unit\nstringify(who, defarray(%s))\nL = L who"%",".join(f'"Name {i}"' for i in range(N)))
        if R.random()<.2: s.append("smpl 2 2 --unit" if N<3 else "smpl 2 3 --unit")
        if R.random()<.15: s.append("smpl $unit != 2 --restrict" if N>2 and not any("--unit" in z for z in s) else "")
    return s,kind
lev=["0.9","0.95","0.99"]; ker=['"gaussian"','"uniform"','""']
def call():
    f=C(["test","test","test","single","dates","monitor","pair","gui","critical","sim"])
    if f=="critical":
        o=opt(dict(test=['"psy"','"psy"','"time"','"sign"','"signdm"','"common"'],lags=["0","1","4","7"],window=["0","5","30","90"],crit=['"mc"','"table"'],nseries=["2","4","1"],seed=["1","NA"]))
        return ["bundle c = exuber_critical(%d, %s)"%(C([15,20,50,100,137,300]),o),"exuber_print(c)"]
    if f=="sim":
        T=C([10,30,60,111]); t=C(["psy1","psy1","psy1","psy2","ps1","ps2","common","coexplosive","shocks"])
        d=dict(innov=['"normal"','"t"','"skewt"','"garch"','"break"','"cir"','"sv"','"long"'],seed=["1","NA"],sigma=["0","1","6.79"])
        if t in("psy1","psy2","ps1","ps2"): d.update(shocks=["{}","mnormal(%d,1)"%(T-1),"mnormal(%d,1)"%T])
        if t in("psy1","ps1","common","coexplosive"): d.update(start=["1","5","20"],end=["9","25","200"])
        if t=="psy1": d.update(coef_noise=["{}","mnormal(%d,1)"%(T-1)],coef_a=["0","1","4"])
        ks=[k for k in d if R.random()<0.45]
        if t=="coexplosive": ks+=C([[],["z_start","z_end"]]); d.update(z_start=["3","NA"],z_end=["8","20"])
        o=[f"{k} = {C(d[k])}" for k in ks]
        if t=="psy1" and R.random()<.5: o+=C([["shift_dates = 5","shift_sizes = 40"],["shift_dates = {3, 9}","shift_sizes = {40, -9}"],["shift_dates = {3, 9}","shift_sizes = 1"],["shift_dates = 99","shift_sizes = 1"]])
        return ["matrix m = exuber_sim(\"%s\", %d%s)"%(t,T,", _("+", ".join(o)+")" if o else "")]
    if f=="test":
        o=opt(dict(test=['"psy"','"time"','"kernel"','"sbz"','"sign"','"signdm"','"common"'],lags=["0","1","2","5","24"],window=["0","1","3","6","10","30","500"],crit=['"auto"','"mc"','"wild"','"wildps"','"table"'],tb=["0","-1","12","40"],level=lev,date_by=['"gsadf"','"sadf"','"svadf"'],min_length=["0","-1","3","50"],multiplier=['"normal"','"rademacher"','"skewed"'],lag_select=['"fixed"','"aic"','"bic"'],kernel=ker,bandwidth=["0","0.01","0.5","5"],panel=["0","1"],seed=["1","NA"]))
        return ["bundle b = exuber(L, %s)"%o,"exuber_plot(b, \"OUTDIR/@.%s\", _(what = \"%s\", show = \"%s\", shade = \"%s\"))"%(C(["png","png","pdf","svg"]),C(["auto","series","timeline","heatmap","roots","null","panel"]),C(["both","series","test"]),C(["period","excess","none"])),"matrix r = exuber_root_table(b)","series d = exuber_dummy(b)","series d = exuber_series(b, \"%s\")"%C(["bsadf","badf","bsadf_cv","badf_cv","above","bubble"]),"bundle q = exuber_redate(b, _(level = %s, date_by = \"%s\", min_length = %s))"%(C(["0.9","0.95","0.99"]),C(["gsadf","sadf","svadf"]),C(["-1","0","4"])),"exuber_print(b)"]
    if f=="single":
        m=C("lbi quantile ssu gssu cs gcs cssq gcssq union root root_cauchy".split())
        o=opt(dict(level=lev,window=["0","2","5","9","400"],tau=["0","0.1","0.5","0.99"],tau_grid=["{0.3, 0.6}","0.5","{}"],union=["0","1"],kernel=ker,bandwidth=["0","0.1"],seed=["3"]))
        return ['bundle o = %s'%o,'o.method = "%s"'%m,"bundle b = exuber_test(L, o)",'exuber_plot(b, "OUTDIR/@.png", _(separate = %s, what = "%s"))'%(C(["0","1"]),C(["auto","auto","fit"]) if m[:4]=="root" else "auto"),"exuber_print(b)"]
    if f=="dates":
        m=C("hls hlw pdc knp recovery".split())
        o=opt(dict(trim=["0.01","0.05","0.1","0.3"],regimes=["3","4"],volatility=["0","1"],breaks=["1","2","3","4","10"],correct=["0","1"],level=lev,window=["0","4","12"],lags=["0","1","4"],min_length=["-1","0","5"],gap=["0","3","20"],kernel=ker,bandwidth=["0","0.2"]))
        return ['bundle o = %s'%o,'o.method = "%s"'%m,"bundle b = exuber_dates(L, o)",'exuber_plot(b, "OUTDIR/@.png")',"exuber_print(b)"]
    if f=="monitor":
        m=C("bootstrap kurozumi fluc cusum cusumv lbi qpwy".split()+["qpsy"])
        o=opt(dict(train=["0.3","0.5","0.9","10","30","0.02"],level=lev,window=["0","4","8","15"],lags=["0","1","4"],lag_select=['"fixed"','"aic"','"bic"'],s0=["0","0.1","0.4","0.8"],boundary=['"asymptotic"','"asymptotic"','"finite"','"bootstrap"'],smooth=["2","20","300"],cbar=["0","2","50"],tau=["0.05","0.5","0.9"],b_alpha=["4.6","2","9"],kernel=ker))
        return ['bundle o = %s'%o,'o.method = "%s"'%m,"bundle b = exuber_monitor(L, o)",'exuber_plot(b, "OUTDIR/@.png")',"exuber_print(b)"]
    if f=="pair":
        m=C(["cobubble","contagion"])
        o=opt(dict(lead_lag=["0","3","-3","NA","40"],max_lag=["0","6","20"],level=lev,window=["0","5","12","100"],delay=["0","2","30"],r_grid=["{}","{0.2, 0.5, 0.9}","seq(0,30)/30"],bandwidth=["0","0.05","1"]))
        return ['bundle o = %s'%o,'o.method = "%s"'%m,"bundle b = exuber_pair(v0, %s, o)"%C(["v0","2*v0+normal()","index+normal()"]),'exuber_plot(b, "OUTDIR/@.png")',"exuber_print(b)"]
    return ["bundle b = exuber_gui(L, null, %d, %d, %d, 99, %d, %d, %d, %d, %d, %d, %d)"%(R.randint(1,6),C([0,1,4]),R.randint(1,3),R.randint(1,3),C([0,3]),R.randint(0,1),R.randint(0,1),C([0,5]),R.randint(0,1),R.randint(0,1))]
jobs=[]
for i in range(N):
    s,k=data(); c=call(); jobs.append("\n".join(s+c).replace("@",f"c{seed}_{i}").replace("OUTDIR",OUT))
os.makedirs(OUT,exist_ok=True)
import threading,queue
homes=queue.Queue()
for h in range(2):
    os.makedirs(f"{OUT}/home{h}/.gretl",exist_ok=True); homes.put(f"{OUT}/home{h}")
def run(a):
    h=homes.get()
    try: return run1(a,h)
    finally: homes.put(h)
def run1(a,h):
    i,s=a; fn=f"{OUT}/s{seed}_{i}.inp"; open(fn,"w").write(s+"\nprint \"@@done\"\n")
    try: o=subprocess.run([g,"-b",fn],capture_output=True,text=True,timeout=240,env=dict(os.environ,LANG="C.UTF-8",HOME=h))
    except subprocess.TimeoutExpired: return i,"TIMEOUT",""
    t=o.stdout+o.stderr
    if "@@done" in o.stdout.split("print \"@@done\"")[-1] or o.returncode==0:
        # suspicious output: missing values in tables
        flag="nan" if re.search(r"(?<![a-z])(nan|NA|inf)(?![a-z])",o.stdout.split("exuber 1.0")[-1]) else "ok"
        return i,flag,t
    if "Error message from" in t and re.search(r"Error message from exuber",t): return i,"message",t
    return i,"RAW",t
with ThreadPoolExecutor(2) as ex: res=list(ex.map(run,enumerate(jobs)))
cnt=collections.Counter(r[1] for r in res); print(g,cnt)
for i,k,t in res:
    if k in("RAW","TIMEOUT","nan"):
        tail=[l for l in t.replace("\r","\n").splitlines() if l.strip() and "simulating" not in l]
        if k=="nan": tail=[l for l in tail if re.search(r"(?<![a-z])(nan|NA|inf)(?![a-z])",l)][:2]
        print(f"--- {k} s{seed}_{i}:"," | ".join(tail[-5:])[:420])
