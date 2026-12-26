#!/usr/bin/env python3
"""回転する魔力の塊から漏れる波を測る（一般魔法理論 第2版の計算 1）

使い方:
  python lump_leak.py --test     数分以内の動作確認
  python lump_leak.py            本計算（5 通り。途中で止めても、終わった分は残り、同じコマンドで続きから）

必要なもの: Python 3, PyTorch, numpy, scipy。CUDA が使えれば自動で GPU を使う。
結果は lump_leak_results.json に保存される。
単位は 1/m_A = 1, F = 1。
"""
import argparse, json, math, os, time
import numpy as np, torch
from scipy.integrate import solve_ivp

M2 = 6.25  # (m_S/m_A)^2

# ---------- 塊の初期形（最低次の近似） ----------
def profile(p, A):
    """f''+2f'/r+(w^2-U(f^2))f=0 の節のない解を、中心振幅 A から求める"""
    U = lambda f: (1 + f*f)**(p - 1)
    rmax = 60.0
    def shoot(w2):
        ev1 = lambda r, y: y[0];  ev1.terminal = True
        ev2 = lambda r, y: y[1] - 1e-14 if r > 0.1 else -1.0;  ev2.terminal = True
        return solve_ivp(lambda r, y: [y[1], -2*y[1]/r - (w2 - U(y[0]))*y[0]], [1e-4, rmax], [A, 0.0],
                         events=[ev1, ev2], rtol=1e-11, atol=1e-13, dense_output=True)
    lo, hi = U(A), 1.0
    for _ in range(60):
        m = .5*(lo + hi); s = shoot(m)
        if len(s.t_events[0]): hi = m      # 0 を横切った: 振動数が高すぎる
        else: lo = m
    s = shoot(lo); w = math.sqrt(lo)
    r = np.linspace(1e-4, s.t[-1], 6000); f = s.sol(r)[0]
    # 遠方は指数の裾につなぐ
    i = np.argmax((f < 1e-3*A) | (np.arange(len(r)) == len(r) - 1)); kap = math.sqrt(max(1 - lo, 1e-6))
    R = np.linspace(0, rmax, 12001); g = np.interp(R, r, f)
    t = R > r[i]; g[t] = f[i]*r[i]/R[t]*np.exp(-kap*(R[t] - r[i]))
    return w, R, g

class Sim:
    def __init__(s, N, L, p, c, dev, dtype=torch.float64, sponge=8.0):
        s.N, s.h, s.p, s.c, s.dev, s.dt_, s.L = N, 2*L/N, p, c, dev, dtype, L
        x = (torch.arange(N, device=dev, dtype=dtype) - N/2 + .5)*s.h
        s.x, s.y, s.z = x[:, None, None], x[None, :, None], x[None, None, :]
        s.r = torch.sqrt(s.x**2 + s.y**2 + s.z**2)
        k = 2*math.pi*torch.fft.fftfreq(N, s.h, device=dev, dtype=dtype); kz = 2*math.pi*torch.fft.rfftfreq(N, s.h, device=dev, dtype=dtype)
        km = math.pi/s.h
        flt = lambda q: torch.exp(-36*(q.abs()/km)**12)
        s.flt = flt(k)[:, None, None]*flt(k)[None, :, None]*flt(kz)[None, None, :]
        s.kx, s.ky, s.kz = k[:, None, None], k[None, :, None], kz[None, None, :]
        s.k2 = s.kx**2 + s.ky**2 + s.kz**2
        w = sponge; t = ((s.r - (L - w))/w).clamp(0, 1.0); s.sp = 1.6*t**3
    def F(s, a): return torch.fft.rfftn(a, dim=(-3, -2, -1))
    def G(s, a): return torch.fft.irfftn(a*s.flt, s=(s.N,)*3, dim=(-3, -2, -1))
    def curlk(s, a): return torch.stack([1j*(s.ky*a[2] - s.kz*a[1]), 1j*(s.kz*a[0] - s.kx*a[2]), 1j*(s.kx*a[1] - s.ky*a[0])])
    def solve_e(s, b, C, f):
        """U(b^2-e^2) e = -C を各点で解く"""
        p, c = s.p, s.c; B = (b*b).sum(0); Cn = torch.sqrt((C*C).sum(0)); G = 1 + B
        # (1+b^2-e^2)^(p-1) e = |C| の解は 0 <= e < sqrt(1+b^2) に必ず 1 つある。右側から Newton 法で下りると飛び出さない
        d = ((.5**.5*G**(p - .5)/Cn.clamp(min=1e-30))**(1/(1 - p))).clamp(min=1e-13, max=.5)
        e = torch.minimum(Cn*G**(1 - p), torch.sqrt(G*(1 - d)))
        for _ in range(8):
            q = G - e*e; U = q**(p - 1); e = e - (U*e - Cn)/(U + 2*e*e*(1 - p)*U/q)
        for _ in range(2):
            X = B - e*e; U = (1 + X)**(p - 1) + 2*c*M2*(f + c*X); dU = (p - 1)*(1 + X)**(p - 2) + 2*c*c*M2
            e = torch.maximum(torch.minimum(e - (U*e - Cn)/(U - 2*e*e*dU), torch.sqrt(G)*(1 - 1e-7)), torch.zeros_like(e))
        X = B - e*e; U = (1 + X)**(p - 1) + 2*c*M2*(f + c*X)
        return -C/U, X, U
    def rhs(s, y, aux=False):
        b, P, f, g = y[0:3], y[3:6], y[6], y[7]
        bk = s.F(b); C = s.G(s.curlk(s.F(P))); e, X, U = s.solve_e(b, C, f)
        Dk = 1j*(s.kx*bk[0] + s.ky*bk[1] + s.kz*bk[2])
        d = torch.empty_like(y)
        d[0:3] = P - s.G(s.curlk(s.F(e)))
        d[3:6] = s.G(torch.stack([1j*s.kx*Dk, 1j*s.ky*Dk, 1j*s.kz*Dk])) - U*b
        d[6] = g; d[7] = s.G(-s.k2*s.F(f)) - M2*(f + s.c*X)
        d -= s.sp*y
        return (d, e, s.G(Dk), X, U) if aux else d
    def step(s, y, dt):
        k1 = s.rhs(y); a = y + dt/6*k1
        k = s.rhs(y + .5*dt*k1); a += dt/3*k; k = s.rhs(y + .5*dt*k); a += dt/3*k; k = s.rhs(y + dt*k); a += dt/6*k
        return a
    def energy(s, y, aux, rcut):
        _, e, D, X, U = aux; p, c = s.p, s.c; b, P, f, g = y[0:3], y[3:6], y[6], y[7]; m = s.r < rcut
        fk = s.F(f); gr = sum(s.G(1j*q*fk)**2 for q in (s.kx, s.ky, s.kz))
        d = .5*(P*P).sum(0) + .5*D*D + (e*e).sum(0)*U + ((1 + X)**p - 1)/(2*p) + .5*M2*(f + c*X)**2 + .5*gr + .5*g*g
        return float((d*m).sum()*s.h**3)

def freq(cen, dts):
    """中心の場の回転角速度"""
    ph = np.unwrap(np.angle(np.array([q[0] + 1j*q[1] for q in cen]))); t = np.arange(len(ph))*dts; W = np.hanning(len(ph)) + 1e-9
    return float(abs(np.polyfit(t, ph, 1, w=W)[0])), float(np.sign(ph[-1] - ph[0]))

def clean(s, y, dt, Tb, Tw, log):
    """走らせながら回転に同期した成分だけを抜き出す（形の振動と、こぼれた波を取り除く）"""
    m = s.N//2; cen = []; nb = int(Tb/dt)
    for it in range(nb):
        if it >= nb//3: cen.append([float(y[0, m, m, m]), float(y[1, m, m, m])])
        y = s.step(y, dt)
        if it % 10 == 9: y = s.G(s.F(y))
    w, sg = freq(cen, dt); n = int(Tw/dt); win = np.blackman(n + 1); cr = torch.zeros_like(y[0:6]); ci = torch.zeros_like(cr); f0 = torch.zeros_like(y[6]); fr = torch.zeros_like(f0); fi = torch.zeros_like(f0); a0 = 0.
    for it in range(n + 1):
        t = it*dt; q = win[it]; cr += q*math.cos(w*t)*y[0:6]; ci += q*math.sin(w*t)*y[0:6]
        f0 += q*y[6]; fr += q*math.cos(2*w*t)*y[6]; fi += q*math.sin(2*w*t)*y[6]; a0 += q*float((y[0:2, m, m, m]**2).sum()**.5)
        y = s.step(y, dt)
        if it % 10 == 9: y = s.G(s.F(y))
    W = win.sum(); z = torch.zeros_like(y); z[0:6] = 2*cr/W; z[6] = (f0 + 2*fr)/W; z[7] = 2*w*2*fi/W
    a1 = float((z[0:2, m, m, m]**2).sum()**.5); z[0:6] *= (a0/W)/a1
    log(f"  形を整えた: w={w:.4f} 中心振幅={a0/W:.3f} (補正 {a0/W/a1:.3f})")
    return z

def run(cfg, dev, log, dtype=torch.float64):
    p, A, c = cfg['p'], cfg['A'], cfg['c']; L, N, T, dt = cfg['L'], cfg['N'], cfg['T'], cfg['dt']; rs = L - 8.8; t0 = time.time()
    w, R, g = profile(p, A); s = Sim(N, L, p, c, dev, dtype)
    f = torch.as_tensor(np.interp(s.r.cpu().numpy().ravel(), R, g).reshape((N,)*3), device=dev, dtype=s.dt_)
    y = torch.zeros((8, N, N, N), device=dev, dtype=s.dt_); y[0] = f
    bd = torch.zeros_like(y[0:3]); bd[1] = w*f
    U = (1 + f*f)**(p - 1); e = -s.G(s.curlk(s.F(bd)))/U; y[3:6] = bd + s.G(s.curlk(s.F(e)))
    y[6] = s.G(s.F(-c*f*f)*M2/(M2 + s.k2)); del bd, U, e, f
    for k in range(cfg['clean']): y = clean(s, y, dt, cfg['Tb'], cfg['Tw'], log)
    # 測定する球面上の格子点（ほぼ一様に 300 点）
    n = 300; i = np.arange(n) + .5; ct = 1 - 2*i/n; ph = math.pi*(1 + 5**.5)*i; st = np.sqrt(1 - ct*ct)
    q = np.stack([st*np.cos(ph), st*np.sin(ph), ct])*rs; idx = np.rint(q/s.h + N/2 - .5).astype(int); pos = (idx - N/2 + .5)*s.h
    ii = [torch.as_tensor(a, device=dev) for a in idx]; rr = np.sqrt((pos**2).sum(0)); nhat = pos/rr
    every = max(1, round(.4/dt)); dts = every*dt; nt = int(round(T/dt)); rec, cen, En = [], [], []; le = max(1, nt//every//20)
    for it in range(nt + 1):
        if it % every == 0:
            aux = s.rhs(y, True); e, D = aux[1], aux[2]
            smp = torch.cat([y[0:6][:, ii[0], ii[1], ii[2]], e[:, ii[0], ii[1], ii[2]], D[ii[0], ii[1], ii[2]][None], y[6:7][:, ii[0], ii[1], ii[2]]])
            rec.append(smp.cpu().numpy()); m = N//2; cen.append([float(y[0, m, m, m]), float(y[1, m, m, m])])
            if (it//every) % le == 0:
                En.append([it*dt, s.energy(y, aux, L - 8), float(torch.sqrt((y[0:3]**2).sum(0).max()))])
                log(f"  t={it*dt:7.1f}/{T}  E/E0={En[-1][1]/En[0][1]:.6f}  |b|max={En[-1][2]:.3f}  {time.time()-t0:.0f}s")
                if not math.isfinite(En[-1][1]) or En[-1][1] < .05*En[0][1]: break
            del aux
        y = s.step(y, dt)
        if it % 10 == 9: y = s.G(s.F(y))
    out = dict(cfg, w_guess=w, E=En, seconds=time.time() - t0, amp=[float(np.hypot(*q)) for q in cen[::5]])
    if math.isfinite(En[-1][1]) and len(rec) > 100: out.update(analyse(np.array(rec), np.array(cen), nhat, rr, dts, En))
    return out

def analyse(a, cen, nhat, rr, dts, En):
    """後半を 2 つの窓に分け、振動数ごとに球面を通る仕事率を出す"""
    nT = len(a); res = []
    for lo, hi in ((.4, .7), (.7, 1.0)):
        i0, i1 = int(lo*nT), int(hi*nT); n = i1 - i0; win = np.blackman(n); nm = (win**2).sum(); om = 2*math.pi*np.fft.fftfreq(n, dts)
        z = np.fft.fft((cen[i0:i1, 0] + 1j*cen[i0:i1, 1])*win); j = np.argmax(np.abs(z)); y0, y1, y2 = np.log(np.abs(z[[j-1, j, (j+1) % n]])); w = abs(om[j] + .5*(y0 - y2)/(y0 - 2*y1 + y2)*2*math.pi/n/dts)
        Z = np.fft.rfft(a[i0:i1]*win[:, None, None], axis=0); o = 2*math.pi*np.fft.rfftfreq(n, dts)
        b, P, e, D, f = Z[:, 0:3], Z[:, 3:6], Z[:, 6:9], Z[:, 9], Z[:, 10]
        S = -D[:, None]*P.conj() + np.cross(e, b.conj(), axis=1)
        k4 = np.sqrt(np.clip(o*o - M2, 0, None))
        pw = lambda x: 2*(x*rr**2).mean(1)*4*math.pi/(n*nm)
        flux = pw((S*nhat[None]).sum(1).real); fphi = pw((k4*o)[:, None]*np.abs(f)**2)
        bw = 8*2*math.pi/n/dts; band = lambda F, c: float(F[np.abs(o - c) < max(bw, .12)].sum())
        E = np.interp((i0 + i1)/2*dts, [q[0] for q in En], [q[1] for q in En])
        r = dict(t=[i0*dts, i1*dts], w=float(w), E=float(E), total=float(flux.sum()), P1=float(flux[(o > .9) & (o < 1.8)].sum()), P_b={str(m): band(flux, m*w) for m in (2, 3, 4, 5)}, P_phi={str(m): band(fphi, m*w) for m in (2, 3, 4)}, P_hi=float(flux[o > 2.3].sum()))
        lg = np.arange(.0, 7.6, .1); r['spec'] = [float(flux[(o >= x) & (o < x + .1)].sum()) for x in lg]; res.append(r)
    return dict(windows=res)

# 第2版の理論（c = 0）。結論に効く順
RUNS = [dict(p=p, A=A, c=0., L=float(math.ceil(math.sqrt(2*math.log(1 + A)/(1 - p)) + 19)), T=400.)
        for p, A in [(.93, 9.), (.87, 12.), (.93, 16.), (.8, 4.), (.9, 8.)]]

def fast(n):
    """FFT が速い偶数の格子点数"""
    while True:
        m = n
        for q in (2, 3, 5):
            while m % q == 0: m //= q
        if m == 1 and n % 2 == 0: return n
        n += 1

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--test', action='store_true'); ap.add_argument('--out', default='lump_leak_results.json'); ap.add_argument('--cpu', action='store_true')
    ap.add_argument('--h', type=float, default=.3, help='格子間隔'); ap.add_argument('--float32', action='store_true', help='単精度で計算（速いが、弱い漏れは測れない）')
    o = ap.parse_args(); dev = torch.device('cuda' if torch.cuda.is_available() and not o.cpu else 'cpu'); torch.set_grad_enabled(False)
    print('device:', torch.cuda.get_device_name(0) if dev.type == 'cuda' else 'CPU', '| torch', torch.__version__, flush=True)
    if dev.type == 'cpu' and not o.test: raise SystemExit('GPU が見つからないので中止した。CUDA 版の PyTorch が入っているか確認してほしい。')
    log = lambda m: print(m, flush=True); runs = RUNS
    if o.test: runs = [dict(p=.7, A=3., c=.0125, L=20., T=45., N=48, dt=.2, clean=1, Tb=6., Tw=10.)]; o.out = 'lump_leak_test.json'
    done = json.load(open(o.out)) if os.path.exists(o.out) and not o.test else []
    for i, r in enumerate(runs):
        r = dict(r); r.setdefault('N', fast(math.ceil(2*r['L']/o.h))); r.setdefault('clean', 2); r.setdefault('Tb', 60.); r.setdefault('Tw', 120.); r.setdefault('dt', round(.32*2*r['L']/r['N'], 4))
        if any(all(d.get(k) == r[k] for k in r) and 'windows' in d for d in done): log(f"[{i+1}/{len(runs)}] 計算済み p={r['p']} A={r['A']}"); continue
        for bits in ([32] if o.float32 else [64, 32]):
            try:
                dt_ = torch.float32 if bits == 32 else torch.float64
                S = Sim(r['N'], r['L'], r['p'], r['c'], dev, dt_); y = torch.zeros((8,) + (r['N'],)*3, device=dev, dtype=dt_); S.step(y, .1)
                sync = torch.cuda.synchronize if dev.type == 'cuda' else (lambda: None); sync(); t = time.time()
                for _ in range(3): S.step(y, .1)
                sync(); t = (time.time() - t)/3*(r['clean']*(r['Tb'] + r['Tw']) + r['T'])/r['dt']; del S, y
                log(f"[{i+1}/{len(runs)}] p={r['p']} A={r['A']} N={r['N']} float{bits} 見込み {t/60:.0f} 分"); res = run(r, dev, log, dt_); res['bits'] = bits; break
            except torch.cuda.OutOfMemoryError:
                res = None; S = y = None; torch.cuda.empty_cache(); log(f'  float{bits} では GPU のメモリが足りない')
        if res is None: continue
        for q in res.get('windows', []): log(f"  w={q['w']:.4f} E={q['E']:.4g} P(3w)={q['P_b']['3']:.3e} P(3w)/E={q['P_b']['3']/q['E']:.2e}")
        done.append(res); json.dump(done, open(o.out + '.tmp', 'w'), indent=1); os.replace(o.out + '.tmp', o.out)
        if dev.type == 'cuda': torch.cuda.empty_cache()
    log(f'終了: {o.out}')
