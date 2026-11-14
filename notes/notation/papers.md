# The papers' notation

Symbols and key equations of three papers, for pointing code to "the symbol $X$ in Eq. $N$ of paper $P$". Equation numbers are as numbered in each LaTeX source: Krause & Eifler (2017) and Fang et al. (2020b) are MNRAS (body numbered 1, 2, …; appendix A1, A2, …); Fang et al. (2020a) is JCAP (numbered by section: 2.1, 5.3, A.3). Sources: the LaTeX sources on arXiv ([1601.05779](https://arxiv.org/abs/1601.05779), [1911.11947](https://arxiv.org/abs/1911.11947), [2004.04833](https://arxiv.org/abs/2004.04833)).

## The papers

**Krause & Eifler (2017)**, "CosmoLike – Cosmological Likelihood Analyses for Photometric Galaxy Surveys" ([arXiv:1601.05779](https://arxiv.org/abs/1601.05779)). Multi-probe LSST forecasts: cosmic shear, galaxy-galaxy lensing, galaxy clustering, cluster number counts and cluster weak lensing, all as Limber, flat-sky angular power spectra $C_{AB}^{ij}(l)$. Defines the weight functions, the halo model and HOD, the photo-z, shear-calibration and cluster nuisance models, and (Appendix A) the multi-probe covariance: Gaussian, connected non-Gaussian (trispectrum) and super-sample. Works in Fourier space only; uses $l$ for the multipole.

**Fang et al. (2020a)**, "Beyond Limber: Efficient computation of angular power spectra for galaxy clustering and weak lensing" ([arXiv:1911.11947](https://arxiv.org/abs/1911.11947)). Non-Limber $C_\ell^{\rm gg}$ and $C_\ell^{{\rm g}e}$ (density, RSD, magnification, shear, NLA intrinsic alignments): the linear part is computed without Limber through FFTLog Hankel transforms, the nonlinear part with Limber. Generalizes FFTLog to derivatives of spherical Bessel functions. Gives the curved-sky $w$, $\gamma_t$, $\xi_\pm$ with bin-averaging, and the curved-sky real-space covariance.

**Fang et al. (2020b)**, "2D-FFTLog: Efficient computation of real space covariance matrices for galaxy clustering and weak lensing" ([arXiv:2004.04833](https://arxiv.org/abs/2004.04833)). Transforms Fourier-space covariances to real space with a 2D FFTLog (double-Bessel integrals), including Gaussian terms and analytic bin-averaging; applied to the flat-sky 3x2pt covariance and checked against the curved-sky covariance (released as CosmoCov). Restates the Limber kernels of Fang et al. (2020a).

## (a) Distances, redshift distributions, tomographic bins

- $\chi$: comoving distance; $a(\chi)$: scale factor; $z(\chi)$; $H(z)$; $c$: speed of light (written $\mathrm{c}$ in Krause & Eifler 2017, Eq. 7). None of the papers writes out $\chi(z)$ as an integral.
- Photometric bin $i$ of population $x\in\{\mathrm{lens},\mathrm{source}\}$ (Krause & Eifler 2017, Eq. 15): $$n^i_x(z)=\int_{z^i_{\mathrm{ph,min},x}}^{z^i_{\mathrm{ph,max},x}}dz_{\mathrm{ph}}\,p^i\left(z_{\mathrm{ph}}\mid z,x\right)$$
- Angular number density of bin $i$ (Eq. 16): $$\bar n_x^i=\int dz\,n_x^i(z)$$
- Gaussian photo-z kernel with scatter $\sigma_{z,x}$ and bias $\Delta^i_{z,x}$ (Eq. 17): $$p^i\left(z_{\mathrm{ph}}\mid z,x\right)=\frac{1}{\sqrt{2\pi}\,\sigma_{z,x}(1+z)}\exp\left[-\frac{\left(z-z_{\mathrm{ph}}-\Delta^i_{z,x}\right)^2}{2\left(\sigma_{z,x}(1+z)\right)^2}\right]$$
- LSST source distribution, $z_{\mathrm{max}}=3.5$ (Eq. 13): $$n_{\mathrm{source}}(z)\equiv\frac{d^2N_{\mathrm{source}}}{dz\,d\Omega}=\bar n_{\mathrm{source}}\frac{\Theta(z_{\mathrm{max}}-z)\,z^{1.24}\exp\left[-\left(z/0.51\right)^{1.01}\right]}{\int_0^{z_{\mathrm{max}}}dz\,z^{1.24}\exp\left[-\left(z/0.51\right)^{1.01}\right]}$$ with $\bar n_{\mathrm{source}}=N_{\mathrm{source}}/\Omega_{\mathrm s}$ (Eq. 14); $\Omega_{\mathrm s}$ is the survey area.
- Fang et al. (2020a), Eq. 5.1 (LSST Y1, DESC SRD; also Fang et al. 2020b, unnumbered, §4.1.1): $$\frac{dN}{dz}\propto z^2\exp\left[-(z/z_0)^\alpha\right]$$ normalized by $n_{\rm eff}$; bins are equally populated and convolved with Gaussian scatter $\sigma_z=0.03(1+z)$ (lens) or $\sigma_z=0.05(1+z)$ (source). $n_z(z)$: normalized redshift distribution (Fang et al. 2020a, §2.1); $n_{\rm lens}(z)$, $n_{\rm src}(z)$: lens and source distributions (Fang et al. 2020b, §4.1.2); $\bar z^i$: mean redshift of bin $i$.

## (b) Weight functions and kernels

**Krause & Eifler (2017).** Observables $A,B\in\{\kappa,\delta_{\mathrm g},\delta_{\lambda_\alpha}\}$; weights $q_A^i(\chi)$.

- Galaxy density (Eq. 5): $$q_{\delta_{\mathrm g}}^i(\chi)=\frac{n_{\mathrm{lens}}^i(z(\chi))}{\bar n_{\mathrm{lens}}^i}\frac{dz}{d\chi}$$
- Cluster density, with Heaviside $\Theta$ (Eq. 6): $$q_{\delta_{\lambda_\alpha}}^i(\chi)=\Theta\left(z(\chi)-z^i_{\lambda,\mathrm{min}}\right)\Theta\left(z^i_{\lambda,\mathrm{max}}-z(\chi)\right)\frac{dV}{d\chi\,d\Omega}$$
- Convergence, lens efficiency (Eq. 7): $$q_\kappa^i(\chi)=\frac{3H_0^2\Omega_m}{2\mathrm c^2}\frac{\chi}{a(\chi)}\int_\chi^{\chi_{\mathrm h}}d\chi'\,\frac{n_{\mathrm{source}}^i(z(\chi'))\,dz/d\chi'}{\bar n_{\mathrm{source}}^i}\frac{\chi'-\chi}{\chi'}$$
- 3D spectra: $P_{\kappa B}=P_{mB}$ (Eq. 8); $P_{\delta_{\mathrm g}B}(k,z)=b_g(z)P_{mB}(k,z)$ (Eq. 9); $P_{\mathrm{mm}}=P_{\mathrm{NL}}$ from the Takahashi et al. (2012) fit.
- Intrinsic alignments in galaxy-galaxy lensing (Eqs. 25–26): $C_{\delta_{\mathrm g}\kappa}^{ij}\to C_{\delta_{\mathrm g}\kappa}^{ij}+C_{\delta_{\mathrm g}I}^{ij}$, $$C_{\delta_{\mathrm g}I}^{ij}(l)=-\int d\chi\,\frac{q_{\delta_{\mathrm g}}^i}{\chi^2}\frac{n_{\mathrm{source}}^j(z)}{\bar n_{\mathrm{source}}^j}\frac{dz}{d\chi}\,b_{\mathrm g}^i(z)\,f_{\mathrm{red}}(z,m_{\mathrm{lim}})\,P_{\delta I}(l/\chi,z,m_{\mathrm{lim}})$$ with $f_{\mathrm{red}}$ the red fraction and $P_{\delta I}$ the intrinsic-orientation–matter cross spectrum (tidal alignment).

**Fang et al. (2020a, 2020b).** Transfer functions $\Delta_\ell^a(k,z)$ and Limber "modified transfer functions" $\tilde\Delta(\chi_\ell)$, with $\chi_\ell=(\ell+1/2)/k$ (Fang et al. 2020a, below Eq. 2.10).

- Galaxy number counts: $\Delta_\ell^{\rm g}=\Delta_\ell^{\rm D}+\Delta_\ell^{\rm RSD}+\Delta_\ell^{\rm M}$ (Fang et al. 2020a, Eqs. 2.2–2.4), with $T_\theta=-H f T_\delta/(1+z)$ and $T_{\phi+\psi}=-3H_0^2\Omega_{\rm m}(1+z)T_\delta/k^2$ (Eq. 2.5); $f(z)$: logarithmic growth rate; $b(z)$: linear bias.
- Magnification kernel (Fang et al. 2020a, Eq. 2.6 with $n_z$; Fang et al. 2020b, Eq. 28 with $n_{\rm lens}$): $$W^{\rm M}(z)=\int_z^\infty dz'\,n_{\rm lens}(z')\frac{b_{\rm mag}(z')}{2}\frac{\chi(z')-\chi(z)}{\chi(z)\chi(z')}$$ $b_{\rm mag}$: magnification bias, $\Delta\delta_{\rm g}=b_{\rm mag}\kappa\delta_{\rm g}$; from a Schechter function, $b_{\rm mag}=-2+2\left(L_{\rm lim}/L_*\right)^{\alpha+1}e^{-L_{\rm lim}/L_*}/\Gamma(\alpha+1,L_{\rm lim}/L_*)$ (Fang et al. 2020a, Eq. 5.9).
- Lensing kernel (Fang et al. 2020a, Eq. 4.7; Fang et al. 2020b, Eq. 29): $$W^{\rm L}(z)=\int_z^\infty dz'\,n_{\rm src}(z')\frac{\chi(z')-\chi(z)}{\chi(z')\chi(z)}$$
- Shape transfer function $\Delta^e=\Delta^\gamma+\Delta^{\rm IA}$ (Fang et al. 2020a, Eqs. 4.6, 4.8); NLA amplitude (Eq. 4.9; Fang et al. 2020b, Eq. 30): $$A_{\rm IA}=-\frac{C_1\rho_{\rm cr}\Omega_{\rm m}}{G(z)}a_{\rm IA}\left(\frac{1+z}{1+z_0}\right)^\eta,\qquad C_1\rho_{\rm cr}\simeq0.0134,\ z_0=0.62$$
- Limber components (Fang et al. 2020a, Eqs. 4.3–4.5, 4.12–4.13): $$\tilde\Delta^{\rm D}(\chi_\ell)=\frac{1}{c}n_z(z(\chi_\ell))\,b(z(\chi_\ell))\,H(z(\chi_\ell))$$ $$\tilde\Delta^{\rm RSD}(\chi_\ell)=\frac{1+8\ell}{(2\ell+1)^2}\frac{f(z(\chi_\ell))}{b(z(\chi_\ell))}\tilde\Delta^{\rm D}(\chi_\ell)-\frac{4}{2\ell+3}\sqrt{\frac{2\ell+1}{2\ell+3}}\frac{f(z(\chi_{\ell+1}))}{b(z(\chi_{\ell+1}))}\tilde\Delta^{\rm D}(\chi_{\ell+1})$$ $$\tilde\Delta^{\rm M}(\chi_\ell)=\frac{3\ell(\ell+1)\Omega_{\rm m}H_0^2(1+z(\chi_\ell))}{c^2k^2}W^{\rm M}(\chi_\ell)$$ $$\tilde\Delta^\gamma(\chi_\ell)=\sqrt{\frac{(\ell+2)!}{(\ell-2)!}}\frac{3\Omega_{\rm m}H_0^2(1+z(\chi_\ell))}{2c^2k^2}W^{\rm L}(z(\chi_\ell)),\qquad \tilde\Delta^{\rm IA}(\chi_\ell)=\sqrt{\frac{(\ell+2)!}{(\ell-2)!}}\frac{n_{\rm src}A_{\rm IA}H}{c(\ell+1/2)^2}$$ Sums: $\tilde\Delta^{\rm g}=\tilde\Delta^{\rm D}+\tilde\Delta^{\rm RSD}+\tilde\Delta^{\rm M}$, $\tilde\Delta^e=\tilde\Delta^\gamma+\tilde\Delta^{\rm IA}$ (combined in Fang et al. 2020b, Eqs. 26–27).

## (c) Angular power spectra

**Limber, flat sky** (Krause & Eifler 2017, Eq. 4): $$C_{AB}^{ij}(l)=\int d\chi\,\frac{q_A^i(\chi)\,q_B^j(\chi)}{\chi^2}P_{AB}(l/\chi,z(\chi))$$

**Limber, Fang's form** (Fang et al. 2020a, Eq. 5.2; Fang et al. 2020b, Eqs. 24–25): $$C_\ell^{e^ie^j}=\frac{2}{2\ell+1}\int_0^\infty dk\,\tilde\Delta^{e^i}(\chi_\ell)\,\tilde\Delta^{e^j}(\chi_\ell)\,P_\delta(k,z(\chi_\ell))$$ and the same with $\tilde\Delta^{{\rm g}^i}\tilde\Delta^{e^j}$ for $C_\ell^{{\rm g}^ie^j}$. $P_\delta$: nonlinear matter power spectrum (HaloFit); $P_{\rm lin}$ from the Eisenstein & Hu transfer function.

**Beyond Limber** (Fang et al. 2020a):

- Full form (Eq. 2.1): $C_\ell^{ab}=\frac{2}{\pi}\int_0^\infty\frac{dk}{k}k^3P_\Phi(k)\Delta_\ell^a(k,z_1)\Delta_\ell^b(k,z_2)$; $P_\Phi$: primordial curvature spectrum.
- Linear growth separation (Eq. 2.9): $P_{\rm lin}(k,z_1,z_2)=P_{\rm lin}(k,0)G(z_1)G(z_2)$; $G(z)$: growth factor.
- Split into Limber nonlinear part plus non-Limber linear part (Eq. 2.10 for DD; unnumbered for gg; Eq. 4.11 for ge): $$C_\ell^{\rm gg}=\frac{2}{2\ell+1}\int_0^\infty dk\,(\tilde\Delta^{\rm g}(\chi_\ell))^2\left(P_\delta(k,z(\chi_\ell))-P_{\rm lin}(k,z_\ell)\right)+\frac{2}{\pi}\int_0^\infty\frac{dk}{k}k^3P_{\rm lin}(k,0)\left[\int d\chi_1\,S^{\rm g}(k,\chi_1)G(z(\chi_1))\right]\left[\int d\chi_2\,S^{\rm g}(k,\chi_2)G(z(\chi_2))\right]$$ (last line of Eq. 4.2), where (Eq. 4.1) $$\Delta_\ell^{\rm g}=\int d\chi\,S^{\rm g}(k,\chi)T_\delta(k,z(\chi)),\quad S^{\rm g}=n_zb\frac{H}{c}j_\ell(k\chi)-n_zf\frac{H}{c}j_\ell''(k\chi)+\frac{3\ell(\ell+1)H_0^2\Omega_{\rm m}(1+z)}{c^2k^2}W^{\rm M}j_\ell(k\chi)$$ and $S^e$ (Eq. 4.10) holds the lensing and IA terms times $\sqrt{(\ell+2)!/(\ell-2)!}\,j_\ell(k\chi)$.
- FFTLog (Eqs. 3.1–3.6): $F(r)=\int_0^\infty\frac{dk}{k}f(k)j_\ell(kr)$; power-law decomposition $f(k_q)=\frac{1}{N}\sum_m c_mk_0^\nu(k_q/k_0)^{\nu+{\rm i}\eta_m}$, $\eta_m=2\pi m/(N\Delta_{\ln k})$, bias index $\nu$ ($\nu=1.01$), window $W_m$; $$F(r_p)=\frac{\sqrt\pi}{4r_p^\nu}{\rm IFFT}\left[c_m^*(k_0r_0)^{{\rm i}\eta_m}g_\ell(\nu-{\rm i}\eta_m)\right],\qquad g_\ell(z)=2^z\frac{\Gamma\left(\frac{\ell+z}{2}\right)}{\Gamma\left(\frac{3+\ell-z}{2}\right)}$$
- Derivatives (Eqs. 3.7–3.12): $F_n(r)=\int_0^\infty\frac{dk}{k}f(k)j_\ell^{(n)}(kr)$, with $g_\ell$ replaced by $\tilde g_\ell(n,z)=4\pi^{-1/2}\int_0^\infty dk\,k^{z-1}j_\ell^{(n)}(k)$; closed forms for $n=1,2$ in Eqs. 3.11–3.12, general $n$ in Eq. A.6.
- Scale-dependent growth (Eqs. 2.13–2.14): $G(k,z)=\sqrt{P_{\rm lin}(k,z)/P_{\rm lin}(k,0)}$, effective $g_{\rm eff}(z,\bar z)$ within a narrow bin.

## (d) Real-space two-point functions

Krause & Eifler (2017) has none (power spectra only). Curved sky (Fang et al. 2020a, Eqs. 5.3–5.5; Fang et al. 2020b, Eqs. 31–33): $$w^i(\theta)=\sum_\ell\frac{2\ell+1}{4\pi}P_\ell(\cos\theta)\,C^{{\rm g}^i{\rm g}^i}(\ell)$$ $$\gamma_t^{ij}(\theta)=\sum_\ell\frac{2\ell+1}{4\pi\ell(\ell+1)}P_\ell^2(\cos\theta)\,C^{{\rm g}^ie^j}(\ell)$$ $$\xi_\pm^{ij}(\theta)=\sum_\ell\frac{2\ell+1}{2\pi\ell^2(\ell+1)^2}\left[G_{\ell,2}^+(\cos\theta)\pm G_{\ell,2}^-(\cos\theta)\right]C^{e^ie^j}(\ell)$$ $P_\ell$, $P_\ell^2$: Legendre and associated Legendre polynomials; $G_{\ell,m}^\pm$: Eq. 4.19 of Stebbins (1996).

Bin-averaging over $[\theta_{\rm min},\theta_{\rm max}]$, $x=\cos\theta$ (Fang et al. 2020a, Eqs. 5.6–5.8): $$\overline{P_\ell}=\frac{\left[P_{\ell+1}(x)-P_{\ell-1}(x)\right]_{\cos\theta_{\rm min}}^{\cos\theta_{\rm max}}}{(2\ell+1)(\cos\theta_{\rm max}-\cos\theta_{\rm min})}$$ $$\overline{P_\ell^2}=\frac{\left[\left(\ell+\frac{2}{2\ell+1}\right)P_{\ell-1}(x)+(2-\ell)xP_\ell(x)-\frac{2}{2\ell+1}P_{\ell+1}(x)\right]_{\cos\theta_{\rm min}}^{\cos\theta_{\rm max}}}{\cos\theta_{\rm max}-\cos\theta_{\rm min}}$$ and $\overline{G_{\ell,2}^+\pm G_{\ell,2}^-}$ (Eq. 5.8, a longer bracket in $P_{\ell-1}$, $P_\ell$, $P_{\ell+1}$ and their derivatives). Weights including prefactors, $\overline{P_\ell^w}$, $\overline{P_\ell^{\gamma_t}}$, $\overline{P_\ell^{\xi_\pm}}$: Fang et al. (2020a), Eqs. 5.12–5.14; Fang et al. (2020b), Eq. 36.

Flat-sky limit (Fang et al. 2020b, Eq. 17): Bessel $J_{n}$ with $n=0$ for $\xi_+$ and $w$, $n=2$ for $\gamma_t$, $n=4$ for $\xi_-$. Angular scale cut (Fang et al. 2020a, Eq. 5.15): $\theta_{\rm min}^{w^i}=R_{\rm min}/\chi(\bar z^i)$.

## (e) Covariances

**Fourier space** (Krause & Eifler 2017, Appendix A): $$\mathrm{Cov}=\mathrm{Cov^G}+\mathrm{Cov^{NG,0}}+\mathrm{Cov^{SSC}}\quad\text{(Eq. A1)}$$

- Gaussian (Eq. A2): $$\mathrm{Cov^G}\left(C_{AB}^{ij}(l_1),C_{CD}^{kl}(l_2)\right)=\frac{4\pi\,\delta_{l_1l_2}}{\Omega_{\rm s}(2l_1+1)\Delta l_1}\Big[\left(C_{AC}^{ik}(l_1)+\delta_{ik}\delta_{AC}N_A^i\right)\left(C_{BD}^{jl}(l_2)+\delta_{jl}\delta_{BD}N_B^j\right)+\left(C_{AD}^{il}(l_1)+\delta_{il}\delta_{AD}N_A^i\right)\left(C_{BC}^{jk}(l_2)+\delta_{jk}\delta_{BC}N_B^j\right)\Big]$$ Noise $N_A^i$ (Table 3, unnumbered): $\sigma_\epsilon^2/\bar n_{\mathrm{source}}^i$ for $\kappa$; $1/\bar n_{\mathrm{lens}}^i$ for $\delta_{\mathrm g}$; $\Omega_{\mathrm s}/\mathcal N^i(\lambda_\alpha)$ for clusters.
- Connected non-Gaussian, projected trispectrum (Eq. A3): $$\mathrm{Cov^{NG,0}}=\frac{1}{\Omega_{\rm s}}\int_{|\mathbf l|\in l_1}\frac{d^2\mathbf l}{A(l_1)}\int_{|\mathbf l'|\in l_2}\frac{d^2\mathbf l'}{A(l_2)}\int d\chi\,\frac{q_A^iq_B^jq_C^kq_D^l}{\chi^6}T_{ABCD}^{ijkl}\left(\mathbf l/\chi,-\mathbf l/\chi,\mathbf l'/\chi,-\mathbf l'/\chi;z(\chi)\right)$$ ($A(l)$: bin area, not defined in the printed text). Trispectrum (Eq. A4): $T_{ABCD}^{ijkl}\approx b_A^ib_B^jb_C^kb_D\,T_{\mathrm m}^{4\mathrm h+3\mathrm h+2\mathrm h}+T_{ABCD}^{ijkl,1\mathrm h}$, with $b_\kappa=1$; one-halo term (Eq. A5) $T^{1\mathrm h}=\int dM\frac{dn}{dM}\langle\tilde u_A^i(k,M)\tilde u_B^j(k,M)\tilde u_C^k(k',M)\tilde u_D^l(k',M)\rangle$; two-cluster case Eq. A6.
- Super-sample (Eq. A7): $$\mathrm{Cov^{SSC}}=\int d\chi\,\frac{q_A^iq_B^jq_C^kq_D^l}{\chi^4}\frac{\partial P_{AB}(l_1/\chi,z(\chi))}{\partial\delta_b}\frac{\partial P_{CD}(l_2/\chi,z(\chi))}{\partial\delta_b}\sigma_b(\Omega_{\rm s};z(\chi))$$ Background variance, disk of radius $\theta_{\mathrm s}=\sqrt{\Omega_{\mathrm s}/\pi}$ (Eq. A8): $$\sigma_b(\Omega_{\rm s};z)=\int\frac{d^2k_\perp}{(2\pi)^2}P_{\mathrm{lin}}(k_\perp,z)\left\lvert\tilde W_{\mathrm s}(k_\perp,z)\right\rvert^2\approx\int\frac{d^2k_\perp}{(2\pi)^2}P_{\mathrm{lin}}(k_\perp,z)\left[\frac{2J_1(k_\perp\chi(z)\theta_{\mathrm s})}{k_\perp\chi(z)\theta_{\mathrm s}}\right]^2$$ Responses (Eqs. A11, A13): $$\frac{\partial P_{AB}}{\partial\delta_b}=\left(\frac{68}{21}-\frac12\frac{d\ln k^3P_{\mathrm{lin}}}{d\ln k}\right)I_A^1(k)I_B^1(k)P_{\mathrm{lin}}+I_{AB}^1(k,k)-\left[b_{A,A\ne\kappa}+b_{B,B\ne\kappa}\right]P_{AB}$$ Eq. A12: rescaling by the survey-mean galaxy density, $\partial\hat P_{\delta_{\mathrm g}B}/\partial\delta_b\approx\partial P_{\delta_{\mathrm g}B}/\partial\delta_b-n\,b_{\mathrm g}P_{\delta_{\mathrm g}B}$.
- Cluster counts: Eq. A14 (shot noise plus super-sample), Eq. A15 (counts × spectra, super-sample only).

**Real space, curved sky** (Fang et al. 2020a, Eq. 5.11; Fang et al. 2020b, Eq. 35): $$\mathrm{Cov}\left(\Xi^{ij}(\theta),\Theta^{km}(\theta')\right)=\sum_\ell\overline{P_\ell^\Xi}\sum_{\ell'}\overline{P_{\ell'}^\Theta}\,\mathrm{Cov}\left(C_\Xi^{ij}(\ell),C_\Theta^{km}(\ell')\right)$$ with $\Xi,\Theta\in\{w,\gamma_t,\xi_+,\xi_-\}$, $C_{\xi_\pm}=C^{ee}$, $C_{\gamma_t}=C^{{\rm g}e}$, $C_w=C^{\rm gg}$; evaluated to $\ell_{\rm max}=50000$.

**Real space, flat sky, 2D-FFTLog** (Fang et al. 2020b):

- Flat-sky transform (Eq. 17): $$\mathrm{Cov}\left(\Xi^{ij}(\theta_1),\Theta^{km}(\theta_2)\right)=\frac{1}{4\pi^2}\int\frac{d\ell_1}{\ell_1}\int\frac{d\ell_2}{\ell_2}\ell_1^2\ell_2^2J_{n(\Xi)}(\ell_1\theta_1)J_{n(\Theta)}(\ell_2\theta_2)\left[\mathrm{Cov^G}+\mathrm{Cov^{NG}}\right]$$ $\mathrm{Cov^{NG}}$: connected four-point plus super-sample.
- In double-Bessel form (Eqs. 18–19): $\sqrt{\theta_1\theta_2}\int\frac{d\ell_1}{\ell_1}\int\frac{d\ell_2}{\ell_2}j_{n(\Xi)-\frac12}(\ell_1\theta_1)j_{n(\Theta)-\frac12}(\ell_2\theta_2)f(\ell_1,\ell_2)$, $f=\frac{1}{2\pi^3}\ell_1^{5/2}\ell_2^{5/2}\left[\mathrm{Cov^G}+\mathrm{Cov^{NG}}\right]$; generic 3D forms $C(r_1,r_2)$ (Eq. 2) and $C_{\rm G}(r_1,r_2)$ (Eq. 3).
- 2D decomposition (Eqs. 4–5): $f(k_p,k_q)=\frac{1}{N^2}\sum_{m,n}\tilde c_{mn}k_0^{-{\rm i}\eta_m}k_0^{-{\rm i}\eta_n}k_p^{\nu_1+{\rm i}\eta_m}k_q^{\nu_2+{\rm i}\eta_n}$; smoothed $c_{mn}=W_mW_n\tilde c_{mn}$; $\nu_1=\nu_2=1.01$; $g_L(z)$ (Eq. 7) as $g_\ell$ above.
- Result on a log grid (Eq. 8): $$C(r_p,r_q)=\frac{\pi}{16r_p^{\nu_1}r_q^{\nu_2}}{\rm IFFT2}\left[c_{mn}^*(k_0r_0)^{{\rm i}(\eta_m+\eta_n)}g_{L_1}(\nu_1-{\rm i}\eta_m)g_{L_2}(\nu_2-{\rm i}\eta_n)\right]$$
- Gaussian term as the diagonal case: $f(k_1,k_2)=\Delta_{\ln k}^{-1}{\rm diag}\{f\}$ (Eq. 9 and text); $\tilde c_{mn}$ is circulant (Eq. 10). The pure-noise term $N_AN_B$ is taken out of the integral (§3, text).
- Bin-averaging with log bin width $\lambda$, $s(z,\lambda)=(e^{\lambda z}-1)/z$ (Eq. 14); 3D: Eqs. 11–16; flat-sky angular (Eqs. 20, 22–23): $$\mathrm{Cov}(\bar\theta_i,\bar\theta_j)=\frac{\pi}{16\bar\theta_{i,\rm min}^{\nu_1-1/2}\bar\theta_{j,\rm min}^{\nu_2-1/2}}{\rm IFFT2}\left[c_{mn}^*(\ell_0\theta_0)^{{\rm i}(\eta_m+\eta_n)}g_{n_1-\frac12}(\nu_1-{\rm i}\eta_m)g_{n_2-\frac12}(\nu_2-{\rm i}\eta_n)\frac{s(\frac52-\nu_1-{\rm i}\eta_m,\lambda)\,s(\frac52-\nu_2-{\rm i}\eta_n,\lambda)}{[s(2,\lambda)]^2}\right]$$ General (non-log) binning: Eq. 21; normalization $B$: Eq. 23.

## (f) Halo model (Krause & Eifler 2017 only)

- $dn/dM$: Tinker et al. (2008, 2010) mass function; $b_{\mathrm h}(M)$: Tinker et al. (2010) bias; $\Delta=200\bar\rho$ (§2.1.1, no formula given).
- NFW profile $\tilde u_{\mathrm m}(k,M)$ with concentration $c(M)$ (Bhattacharya et al. 2011), $x=kR_{200}(M)/c(M)$, Si/Ci sine and cosine integrals (Eq. 12).
- Cluster model: counts $\mathcal N^i(\lambda_\alpha)$ (Eq. 1); $\ln[\bar M(\lambda)/(M_\odot/h)]=C_\lambda+a_\lambda\ln[\lambda/60]+b_\lambda\ln[1+z]$ (Eq. 2); log-normal $p(M\mid\lambda,z)$ with scatter $\sigma_{\ln M\mid\lambda}$ (Eq. 3); $P_{\delta_{\lambda_\alpha}m}$ (Eq. 10); mean cluster bias $b_{\lambda_\alpha}(z)$ (Eq. 11).
- HOD (Eqs. 22–23): $$\langle N_{\mathrm c}(M)\rangle=\frac12\left[1+\mathrm{erf}\left(\frac{\log M-\log M_{\mathrm{min}}}{\sigma_{\ln M}}\right)\right],\quad\langle N_{\mathrm s}(M)\rangle=\Theta(M-M_0)\left(\frac{M-M_0}{M_1'}\right)^{\alpha_{\mathrm{sat}}},\quad\langle N_{\mathrm g}\rangle=\langle N_{\mathrm c}\rangle\left[f_{\mathrm c}+\langle N_{\mathrm s}\rangle\right]$$ HOD spectra $P_{\mathrm{gm}}$, $P_{\mathrm{gg}}$ with $b_{\mathrm{HOD}}(z)$ and satellite profile $\tilde u_{\mathrm s}$: Eq. 24.
- Halo-model integrals (Eq. A9): $I_A^\alpha(k)=\int dM\frac{dn}{dM}b_{\mathrm h,\alpha}(M)\langle\tilde u_A^i(k,M)\rangle$, $I_{AB}^\alpha(k,k')$ likewise with two profiles; $b_{\mathrm h,0}=1$, $b_{\mathrm h,\ge2}=0$. Then $P_{AB}=P_{\mathrm{lin}}I_A^1I_B^1+I_{AB}^0$ (Eq. A10). Per-observable bias $b_A^i$ and profile $\tilde u_A^i$: Table 3.

## (g) Nuisance parameters

| Quantity | Krause & Eifler (2017) | Fang et al. (2020a, 2020b) |
| --- | --- | --- |
| Photo-z | bias $\Delta^i_{z,x}$ and scatter $\sigma_{z,x}$ inside the kernel (Eq. 17) | shift $n^i(z)=\hat n^i(z-\Delta_z^i)$, $\Delta^i_{z,\rm lens}$, $\Delta^i_{z,\rm source}$ (unnumbered, §5.1.3 / §4.1.3) |
| Shear calibration | $C_{\kappa\kappa}^{ij}\to(1+m^i)(1+m^j)C_{\kappa\kappa}^{ij}$, $C_{\delta_{\mathrm g}\kappa}^{ij}\to(1+m^j)C_{\delta_{\mathrm g}\kappa}^{ij}$ (Eq. 18) | same on $\xi_\pm^{ij}$ and $\gamma_t^{ij}$ (2020a Eq. 5.10; 2020b Eq. 34) |
| Galaxy bias | $b_{\mathrm g}^i$, one per lens bin (Eq. 9) | $b^i$ (fiducial $b_i=1.05/G(\bar z^i)$ for LSST) |
| Magnification | none | $b_{\rm mag}^i$ |
| IA | 4 IA plus 6 luminosity-function parameters (§4.4; model of Krause et al. 2016) | $a_{\rm IA}$, $\eta$ (2020a Eq. 4.9; 2020b Eq. 30) |
| Clusters | $C_\lambda$, $\alpha_\lambda$, $\beta_\lambda$, $\sigma_{\ln M\mid\lambda}$, completeness $c_\lambda^i$ (Eq. 19) | none |

Likelihood: Krause & Eifler (2017), Eq. 20; Fang et al. (2020a), Eq. 5.16; Fang et al. (2020b), Eq. 1.

## Same quantity, different symbols

- Multipole: $l$ (Krause & Eifler 2017); $\ell$ (Fang et al.).
- Kernels: $q_\kappa^i(\chi)$ and $q_{\delta_{\mathrm g}}^i(\chi)$ (Krause & Eifler 2017) against $W^{\rm L}(z)$ and $\tilde\Delta^e$, $\tilde\Delta^{\rm D}$ (Fang et al.); the prefactors differ ($q_\kappa$ includes $3H_0^2\Omega_m\chi/(2\mathrm c^2a)$).
- Limber argument: $k=l/\chi$ (Krause & Eifler 2017); $\chi_\ell=(\ell+1/2)/k$ (Fang et al. 2020a); $\chi_\ell=\ell/k$ (Fang et al. 2020b, §4.1.2 text).
- Tracer labels: $\kappa$, $\delta_{\mathrm g}$ (Krause & Eifler 2017); $e$ (shape), ${\rm g}$ (Fang et al.).
- Source distribution: $n_{\mathrm{source}}$ (Krause & Eifler 2017); $n_{\rm src}$ (Fang et al.); lens: $n_{\mathrm{lens}}$ (both), $n_z$ (Fang et al. 2020a, §2).
- Nonlinear matter spectrum: $P_{\mathrm{mm}}=P_{\mathrm{NL}}$ (Krause & Eifler 2017); $P_\delta$ (Fang et al.).
- Galaxy bias: $b_g(z)$, $b_{\mathrm g}^i$ (Krause & Eifler 2017); $b(z)$, $b^i$, $b_i$ (Fang et al.).
- Shape noise: $\sigma_\epsilon$ (Krause & Eifler 2017; Fang et al. 2020b text); $\sigma_e$ (Fang et al. 2020a; both Fang tables).
- Survey area: $\Omega_{\mathrm s}$ (Krause & Eifler 2017); $\Omega_{\rm survey}$ (Fang et al. tables).
- Shear calibration: $m^i$ (text) and $m_i$ (Table 1) in Krause & Eifler (2017).
- Mass–richness relation in Krause & Eifler (2017): Eq. 2 writes $C_\lambda$, $a_\lambda$, $b_\lambda$; the text after it says $c_\lambda$; Table 1 and §3.2 write $C_\lambda$, $\alpha_\lambda$, $\beta_\lambda$.
- Non-Gaussian covariance: $\mathrm{Cov^{NG,0}}$ and $\mathrm{Cov^{SSC}}$ separately (Krause & Eifler 2017); $\mathrm{Cov^{NG}}$ for both together (Fang et al. 2020b).
- Tomographic indices of the covariance: $i,j,k,l$ (Krause & Eifler 2017); $i,j,k,m$ (Fang et al.).
