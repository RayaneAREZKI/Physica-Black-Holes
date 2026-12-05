# Recherche physique — Trous noirs, d'Einstein à aujourd'hui

Ce document rassemble les équations de référence implémentées dans le moteur physique `physica-engine` et utilisées par la simulation `Physica`. Unités : SI sauf indication ; géométrisé (G = c = 1) noté explicitement.

## 1. Contexte historique

- **1915** : Albert Einstein publie les équations du champ de la relativité générale.
- **1916** : Karl Schwarzschild trouve la première solution exacte (vide, symétrie sphérique) — trou noir non tournant.
- **1963** : Roy Kerr trouve la solution du trou noir tournant.
- **1974** : Hawking — rayonnement quantique des trous noirs.
- **2019** : Event Horizon Telescope publie la première image de l'ombre d'un trou noir (M87*), confirmant les prédictions de l'ombre et de l'anneau de photons.

## 2. Équations du champ d'Einstein (1915)

\[
G_{\mu\nu} + \Lambda g_{\mu\nu} = \frac{8\pi G}{c^4} T_{\mu\nu}
\]

avec \(G_{\mu\nu} = R_{\mu\nu} - \tfrac12 R g_{\mu\nu}\) (tenseur d'Einstein), \(R_{\mu\nu}\) tenseur de Ricci, \(R\) curvature scalaire, \(T_{\mu\nu}\) tenseur énergie-impulsion, \(\Lambda\) constante cosmologique. Couplage \(\kappa = 8\pi G/c^4 \approx 2.077\times 10^{-43}\,\mathrm{N^{-1}}\).

En vide (\(T_{\mu\nu} = 0, \Lambda = 0\)) : \(R_{\mu\nu} = 0\). La solution de Schwarzschild en est la solution vide sphérique symétrique unique (théorème de Birkhoff).

**Source** : [Einstein field equations — Wikipedia](https://en.wikipedia.org/wiki/Einstein_field_equations)

## 3. Métrique de Schwarzschild (1916)

En coordonnées de Schwarzschild \((t, r, \theta, \phi)\), signature \((-,+,+,+)\), unités géométrisées (\(G=c=1\)), \(M = GM_{\rm kg}/c^2\) exprimée en mètres :

\[
ds^2 = -\left(1-\frac{r_s}{r}\right)c^2dt^2 + \left(1-\frac{r_s}{r}\right)^{-1}dr^2 + r^2(d\theta^2 + \sin^2\theta\,d\phi^2)
\]

\[
r_s = \frac{2GM}{c^2} = 2M \quad \text{(rayon de Schwarzschild)}
\]

- **Horizon des événements** : \(r = r_s = 2M\).
- **Sphère des photons** (orbite circulaire instable de la lumière) : \(r = \tfrac32 r_s = \tfrac{3GM}{c^2} = 3M\).
- **Orbites circulaires stables** : \(r > 3r_s = 6M\) (ISCO d'une particule massive ; pour un photon la dernière orbite stable n'existe pas en dessous de \(1.5 r_s\)).
- **Dilatation du temps** (observateur immobile à \(r\), observé à l'infini) :

\[
d\tau = \sqrt{1-\frac{r_s}{r}}\,dt
\]

- **Décalage gravitationnel vers le rouge** (émetteur immobile à \(r\), récepteur à l'infini) :

\[
1+z = \frac{1}{\sqrt{1-r_s/r}}, \qquad g \equiv \frac{\nu_{\rm obs}}{\nu_{\rm emit}} = \sqrt{1-\frac{r_s}{r}}
\]

**Sources** : [Schwarzschild metric — Wikipedia](https://en.wikipedia.org/wiki/Schwarzschild_metric) · [Photon sphere — Wikipedia](https://en.wikipedia.org/wiki/Photon_sphere) · [MIT OCW 8.033 — Schwarzschild summary](https://ocw.mit.edu/courses/8-033-relativity-fall-2006/5dae4a0c2d69b367951ddea5e17a2cea_schwarzschild.pdf)

## 4. Géodésiques nulles et déviation de la lumière

Équation géodésique :

\[
\frac{d^2x^\mu}{d\lambda^2} + \Gamma^\mu_{\alpha\beta}\frac{dx^\alpha}{d\lambda}\frac{dx^\beta}{d\lambda} = 0
\]

Pour un photon dans le champ de Schwarzschild, le mouvement est plan. En posant \(u = 1/r\) et \(b = L/E\) (paramètre d'impact) :

\[
\frac{d^2u}{d\phi^2} + u = \frac{3GM}{c^2}u^2 = \frac{3}{2}r_s u^2
\]

Intégrale première (équivalent énergétique) :

\[
\left(\frac{dr}{d\lambda}\right)^2 = E^2 - \left(1-\frac{r_s}{r}\right)\frac{L^2}{r^2}
\]

- **Paramètre d'impact critique** (séparation capture / évasion) :

\[
b_{\rm crit} = 3\sqrt{3}\,\frac{GM}{c^2} \approx 5.196\,M
\]

Un photon avec \(b < b_{\rm crit}\) est capturé par l'horizon ; \(b > b_{\rm crit}\) est dévié et retourne à l'infini.

- **Angle de déviation faible** (lumière passant à distance d'impact \(b \gg r_s\)) :

\[
\alpha \approx \frac{4GM}{c^2 b}
\]

- **Rayon de l'ombre** observé à l'infini (trou noir de Schwarzschild) : \(r_{\rm sh} = b_{\rm crit} = 3\sqrt{3}\,GM/c^2\), soit un diamètre apparent de \(\approx 5.2\,r_s\).

**Sources** : [Schwarzschild geodesics](https://www.mysimulator.uk/cosmology/schwarzschild-geodesics/) · [Black hole shadow simulations](https://www.mysimulator.uk/relativity/black-hole-simulator-3d-geodesic-ray-tracing-lensing-accretion-disk-photon-ring-lab/)

## 5. Métrique de Kerr (1963) — trou noir tournant

Coordonnées de Boyer-Lindquist \((t, r, \theta, \phi)\), \(a = J/(Mc)\) (moment angulaire spécifique), \(\Sigma = r^2 + a^2\cos^2\theta\), \(\Delta = r^2 - r_s r + a^2\) :

\[
ds^2 = -\left(1-\frac{r_s r}{\Sigma}\right)c^2dt^2 + \frac{\Sigma}{\Delta}dr^2 + \Sigma d\theta^2
+ \left(r^2+a^2+\frac{r_s r a^2\sin^2\theta}{\Sigma}\right)\sin^2\theta\,d\phi^2
- \frac{2r_s r a\sin^2\theta}{\Sigma}\,c\,dt\,d\phi
\]

- **Horizons** (\(\Delta = 0\)) :

\[
r_\pm = \frac{r_s \pm \sqrt{r_s^2 - 4a^2}}{2}
\]

- **Ergosphère** (limite statique \(g_{tt} = 0\)) :

\[
r_{\rm stat}(\theta) = \frac{r_s + \sqrt{r_s^2 - 4a^2\cos^2\theta}}{2}
\]

- **Traînage de cadre** (vitesse angulaire d'un observateur ZAMO) :

\[
\Omega = -\frac{g_{t\phi}}{g_{\phi\phi}} = \frac{2Mar}{(r^2+a^2)^2 - a^2\Delta\sin^2\theta}
\]

**Sources** : [Kerr metric — Wikipedia](https://en.wikipedia.org/wiki/Kerr_metric) · [Boyer–Lindquist coordinates — Wikipedia](https://en.wikipedia.org/wiki/Boyer%E2%80%93Lindquist_coordinates)

## 6. Disque d'accrétion — modèle Novikov-Thorne

Disque mince, optiquement épais, en équilibre thermique local, rayonnement comme un corps noir. Flux rayonné par unité de surface disque :

\[
F(r) = \frac{3GM\dot{M}}{8\pi r^3} f(r), \qquad f(r) = 1 - \sqrt{\frac{r_{\rm in}}{r}}
\]

avec \(\dot{M}\) le taux d'accrétion et \(r_{\rm in}\) le rayon de bord intérieur (ISCO : \(6GM/c^2\) pour Schwarzschild). Température effective :

\[
T_{\rm eff}(r) = \left(\frac{F(r)}{\sigma_{\rm SB}}\right)^{1/4}
\]

Corrections relativistes (Page & Thorne) : facteur de capture par l'horizon et termes de l'énergie angulaire spécifique — implémentés de façon simplifiée dans le moteur via le facteur de transfert \(g\).

**Sources** : [Novikov-Thorne model — emergentmind](https://www.emergentmind.com/topics/novikov-thorne-accretion-disk-model) · [Thin Accretion Disks — Springer](https://link.springer.com/chapter/10.1007/978-981-10-4524-0_6)

## 7. Transfert radiatif observé

Le rayonnement spécifique transforme comme \(I_\nu/\nu^3\) invariante le long d'un rayon. Le facteur de décalage total observé à l'infini :

\[
g = \frac{\nu_{\rm obs}}{\nu_{\rm emit}} = \frac{-(k_\mu u^\mu)_{\rm obs}}{-(k_\nu u^\nu)_{\rm emit}}
\]

Pour un émetteur sur une orbite keplérienne dans le disque de Schwarzschild (\(\Omega = \sqrt{M/r^3}\)) vu par un observateur à l'infini :

\[
g(r, b) = \frac{\sqrt{1-3M/r}}{1 - b\,\Omega(r)}
\]

avec le signe de \(b\Omega\) donnant l'approche (Doppler bleu, brillant) ou le recul (rouge, foncé). L'intensité bolométrique observée s'échelonne comme \(g^4\), et la couleur observée correspond à un corps noir de température \(T_{\rm obs} = g\,T_{\rm eff}(r)\). La lentille gravitationnelle dévie les rayons, créant l'ombre au centre, l'anneau de photons brillant au bord de l'ombre (\(b \approx b_{\rm crit}\)), et les images secondaires du disque.

## 8. Méthode de rendu : ray-tracing rétro relativiste

Pour chaque pixel de la caméra :
1. on construit le rayon initial (position, direction) ;
2. on intègre sa géodésique nulle dans le espace-temps de Schwarzschild (intégrateur Runge-Kutta adapté) ;
3. si le rayon croise l'horizon (\(r < r_s\)) → pixel noir (ombre) ;
4. s'il traverse le disque d'accrétion (\(r_{\rm in} < r < r_{\rm out}\), plan équatorial) → couleur et intensité par corps noir + facteur \(g\) ;
5. s'il s'échappe à l'infini → fond d'étoiles (éventuellement lentillé par le trou noir).

Ce procédé génère **lui-même** la forme (ombre circulaire), les couleurs (dégradé corps noir du disque : rouge extérieur → blanc-bleu intérieur) et la lumière (courbure des rayons, anneau de photons, Doppler/rouge gravitationnel) — c'est la même méthode de principe que celle utilisée pour l'image du trou noir Gargantua dans *Interstellar* (Double Negative, équations de Kerr, rendu par backward ray-tracing).
