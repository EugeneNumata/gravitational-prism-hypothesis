"""GPH-01E: idealized frequency-domain dispersion injection/recovery.
Dependencies: numpy, scipy. Optional CLI: --trials 200 --seed 20261218.
This is NOT a fit to real GW data, nor a prediction of Earth's material response.
"""
import argparse
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2

G = 6.67430e-11
C = 299792458.0
RHO_EARTH = 5513.0
L_EARTH = 12714e3
A_EARTH = G * RHO_EARTH * L_EARTH / C  # Hz; illustrative extrapolation


def experiment(trials=200, seed=20261218):
    rng = np.random.default_rng(seed)
    f = np.arange(30., 300.01, .5)
    # Leading-order inspiral amplitude and phase; source template assumed known.
    # Flat whitened noise, real and imaginary parts each N(0,1).
    amp = (f / 100.)**(-7/6)
    amp /= np.linalg.norm(amp)
    mc_seconds = 26.0 * 4.92549095e-6
    psi = 3./128. * (np.pi * mc_seconds * f)**(-5/3) - np.pi/4
    template = amp * np.exp(1j * psi)
    X = np.column_stack((np.ones_like(f), 2*np.pi*f, 1/f))
    # Weighted QR improves conditioning: all three coefficients remain free.
    _, R = np.linalg.qr(amp[:, None] * X)
    Z = np.linalg.solve(R.T, X.T).T
    # A is in Hz, t in seconds; Fisher covariance = (X' W X)^-1 / SNR^2.
    Rinv = np.linalg.inv(R)
    sigma_unit = np.linalg.norm(Rinv[2])
    cutoff = chi2.ppf(.95, 1)

    def fit(d, snr, full):
        B = Z[:, :3 if full else 2]
        base = snr * template
        def pred(q): return base * np.exp(1j * (B @ q))
        def residual(q):
            e = pred(q) - d
            return np.r_[e.real, e.imag]
        def jac(q):
            j = 1j * pred(q)[:, None] * B
            return np.vstack((j.real, j.imag))
        sol = least_squares(residual, np.zeros(B.shape[1]), jac=jac,
                            max_nfev=100, ftol=1e-9, xtol=1e-9, gtol=1e-9)
        if not sol.success:
            raise RuntimeError(sol.message)
        q = np.pad(sol.x, (0, 3-len(sol.x)))
        return np.linalg.solve(R, q), 2*sol.cost

    print(f'Illustrative Earth A = {A_EARTH:.8e} Hz; phase at 100 Hz = {A_EARTH/100:.8e} rad')
    print(f'Band 30–300 Hz; trials per scenario {trials}; threshold delta chi2={cutoff:.4f}')
    print('SNR   sigma_A(Hz)   3sigma(Hz)   null_reject   3sigma_detect   Ahat_3sigma_mean   Ahat_3sigma_std')
    for snr in (10, 20, 50, 100):
        sig = sigma_unit/snr
        rates, recovered = [], []
        for injection in (0., 3*sig):
            hits, est = 0, []
            beta = np.array([.25, .00015, injection])
            signal = snr * template * np.exp(1j*(X@beta))
            for _ in range(trials):
                d = signal + rng.normal(size=f.size) + 1j*rng.normal(size=f.size)
                p0, c0 = fit(d, snr, False)
                p1, c1 = fit(d, snr, True)
                hits += (c0-c1 > cutoff)
                est.append(p1[2])
            rates.append(hits/trials)
            recovered.append(est)
        print(f'{snr:3d}   {sig:11.5g}   {3*sig:11.5g}   {rates[0]:11.3f}   {rates[1]:13.3f}   {np.mean(recovered[1]):17.5g}   {np.std(recovered[1],ddof=1):16.5g}')
    # Bandwidth comparison, same SNR and same flat noise convention.
    print('Bandwidth comparison at SNR 20:')
    for lo, hi in ((30,300),(50,150),(80,120)):
        ff=np.arange(float(lo),float(hi)+.01,.5)
        w=(ff/100)**(-7/6);w/=np.linalg.norm(w)
        xx=np.column_stack((np.ones_like(ff),2*np.pi*ff,1/ff))
        _,rr=np.linalg.qr(w[:,None]*xx)
        print(f'{lo}-{hi} Hz: sigma_A={np.linalg.norm(np.linalg.inv(rr)[2])/20:.6g} Hz')

if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trials',type=int,default=200)
    p.add_argument('--seed',type=int,default=20261218)
    a=p.parse_args()
    experiment(a.trials,a.seed)
