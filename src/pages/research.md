---
layout: ../layouts/Page.astro
title: Research
---
<h2 class="message" align="center">Interests</h2>

<div class="interests-container" style="display: flex; flex-wrap: wrap; gap: 2rem; align-items: center; justify-content: space-between; margin-bottom: 2rem;">
    <div class="interests-list" style="flex: 1 1 300px;">
        <ul style="list-style-type:none; padding: 0; margin: 0; line-height: 2.5;">
        	<li class="hover-item cursor-pointer text-link" data-img="/research_imgs/mspl.png">Multivariate splines</li>
        	<li class="hover-item cursor-pointer text-link" data-img="/research_imgs/iga_alt.png">Isogeometric analysis</li>
        	<li class="hover-item cursor-pointer text-link" data-img="/research_imgs/cagd.png">Computer-aided geometric design</li>
        	<li class="hover-item cursor-pointer text-link" data-img="/research_imgs/sps.png">Structure-preserving discretizations</li>
        	<li class="hover-item cursor-pointer text-link" data-img="/research_imgs/sml.png"><a href="https://www.tudelft.nl/en/ai/machina/">Scientific machine learning</a></li>
        </ul>
    </div>
    <div class="interests-image" style="flex: 1 1 300px; display: flex; justify-content: center; height: 280px;">
        <img id="dynamic-img" src="/research_imgs/tension.gif" style="max-width: 100%; height: 100%; object-fit: contain; border-radius: 8px;" alt="Research Interest" />
    </div>
</div>

<script>
    const items = document.querySelectorAll('.hover-item');
    const imgDisplay = document.getElementById('dynamic-img');
    const defaultImg = '/research_imgs/tension.gif';

    items.forEach(item => {
        item.addEventListener('mouseenter', () => {
            if (imgDisplay) imgDisplay.src = item.getAttribute('data-img');
        });
        item.addEventListener('mouseleave', () => {
            if (imgDisplay) imgDisplay.src = defaultImg;
        });
    });
</script>

<!--
<a class="hover-img">Multivariate splines<img src="http://placehold.it/150x150" alt="image" height="170"></a>
<a class="hover-img">Isogeometric Analysis<img src="http://placehold.it/150x150" alt="image" height="280"></a>
<a class="hover-img">Computer-aided geometric design<img src="http://placehold.it/150x150" alt="image" height="280"></a>

<a class="hover-img">Structure-preserving discretizations<img src="http://placehold.it/150x150" alt="image" height="170"></a>
<a href="https://www.tudelft.nl/en/ai/machina/">Scientific machine learning</a>
-->

<h2 class="message" align="center">Thesis topics for students</h2>

Contact me for BSc and MSc thesis projects.
Some open projects can be found on [this list on Kees Vuik's webpage](https://diamhomes.ewi.tudelft.nl/~kvuik/afstudeer_eng.html).

<h2 class="message" align="center">Open-source software</h2>
<p align="center">
<a href="https://mantisfem.github.io/Mantis.jl/stable/">
  <img src="/research_imgs/mantis_logo.png" width="280" alt="Mantis.jl">
</a>
</p>


<h2 class="message" align="center">Scientific publications</h2>

<h3 align="center">Preprints</h3>

* <i>Locally refinable discrete BGG spline complexes.</i><br>
D. Cabanas and D. Toshniwal.<br>
[arXiv:2612.15234 (math)](https://arxiv.org/abs/2612.15234)

* <i>A stable discretization for periodic solutions of the three-dimensional linear shallow water equations.</i><br>
C.R. van Ooijen, Y.M. Dijkstra, H.M. Schuttelaars and D. Toshniwal.

* <i>Reinforcement Learning to Choose Optimizers.</i><br>
M. van der Schelling, D. Toshniwal and M. Bessa.<br>
[arXiv:2609.01811 (cs.NE)](https://arxiv.org/abs/2609.01811)

* <i>Adaptively-refinable polar-spline discrete differential forms: hierarchical construction, exactness, and
applications.</i><br>
D. Cabanas, D. Toshniwal and R. Vazquez.<br>
[arXiv:2609.03461 (math.NA)](https://arxiv.org/abs/2609.03461)

* <i>Isogeometric de Rham complex discretization in solid toroidal domains.</i><br>
F. Patrizi and D. Toshniwal.<br>
[arXiv:2106.10470 (math.NA)](https://arxiv.org/abs/2106.10470)

<h3 align="center">Published/Accepted</h3>

* <i>Weakly-C<sup>1</sup> solutions to the biharmonic problem on multi-patch domains.</i><br>
J. Dekker, A. Palha and D. Toshniwal.<br>
Journal of Computational and Applied Mathematics, 494, Article 118179, 2027.
[paper (open access)](https://doi.org/10.1016/j.cam.2026.118179)

* <i>Decoupled structure-preserving discretization of incompressible MHD equations with general boundary conditions.</i><br>
Y. Zhang, A. Palha, A. Brugnoli, D. Toshniwal and M. Gerritsma.<br>
International Journal for Numerical Methods in Fluids (accepted), 2026. [paper](https://doi.org/10.1002/fld.70118) [arXiv:2410.23973 (math.NA)](https://arxiv.org/abs/2410.23973)

* <i>Isogeometric discrete differential forms with Tchebycheffian B-splines.</i><br>
C. Manni, H. Speleers and D. Toshniwal.<br>
Journal of Computational Physics, 566, Article 115195, 2026.
[paper (open access)](https://doi.org/10.1016/j.jcp.2026.115195)

* <i>Structure-preserving variational multiscale stabilization for the incompressible Navier-Stokes equations.</i><br>
K. Dijkstra and D. Toshniwal.<br>
Computer Methods in Applied Mechanics and Engineering, 461A, Article 119138, 2026.
[paper (open access)](https://doi.org/10.1016/j.cma.2026.119138)

* <i>Construction of exact refinements for the two-dimensional HB/THB-spline de Rham complex.</i><br>
D. Cabanas, K. Shepherd, D. Toshniwal and R. Vazquez.<br>
SIAM Journal of Scientific Computing, 48(5), A3060-A3085, 2026.
[paper (open access)](https://doi.org/10.1137/25M1778924)

* <i>Macro-element refinement schemes for THB-splines: Applications to Bézier projection and structure-preserving discretizations.</i><br>
K. Dijkstra, C. Giannelli and D. Toshniwal.<br>
Computer Methods in Applied Mechanics and Engineering, 452A, Article 118707, 2026.
[paper (open access)](https://doi.org/10.1016/j.cma.2025.118707)

* <i>Locally-verifiable sufficient conditions for exactness of the hierarchical B-spline discrete de Rham complex in ℝ<sup>n</sup>.</i><br>
K. Shepherd and D. Toshniwal.<br>
Foundations of Computational Mathematics, 2024.
[paper (open access)](https://doi.org/10.1007/s10208-024-09659-6)


* <i>A characterization of linear independence of THB-splines in ℝ<sup>n</sup> and application to B´ezier projection.</i><br>
K. Dijkstra and D. Toshniwal.<br>
Springer INdAM series: Approximation Theory and Numerical Analysis meet Algebra, Geometry, Topology, 2024.
[paper](https://link.springer.com/chapter/10.1007/978-981-97-6508-9_6)

* <i>A comparison of smooth basis constructions for isogeometric analysis.</i><br>
H.M. Verhelst, P. Weinmüller, A. Mantzaflaris, T. Takacs and D. Toshniwal.<br>
Computer Methods in Applied Mechanics and Engineering, 419, Article 116659, 2024.
[paper (open access)](https://doi.org/10.1016/j.cma.2023.116659)


* <i>Almost C<sup>1</sup> splines: Biquadratic splines on unstructured quadrilateral meshes and their application to fourth order problems.</i><br>
T. Takacs and D. Toshniwal.<br>
Computer Methods in Applied Mechanics and Engineering, 403 A, Article 115640, 2023.
[paper (open access)](https://doi.org/10.1016/j.cma.2022.115640)


* <i>Algebraic methods to study the dimension of supersmooth spline spaces.</i><br>
D. Toshniwal and N. Villamizar.<br>
Advances in Applied Mathematics, 142, Article 102412, 2023.
[paper (open access)](https://doi.org/10.1016/j.aam.2022.102412)

* <i>An optimally convergent smooth blended B-spline construction for semi-structured quadrilateral and hexahedral meshes.</i><br>
K.J. Koh, D. Toshniwal and F. Cirak.<br>
Computer Methods in Applied Mechanics and Engineering, 399, Article 115438, 2022.
[paper](https://doi.org/10.1016/j.cma.2022.115438), [preprint](https://arxiv.org/abs/2111.04401)

* <i>Quadratic splines on quad-tri meshes: Construction and an application to simulations on watertight reconstructions of trimmed surfaces.</i><br>
D. Toshniwal.<br>
Computer Methods in Applied Mechanics and Engineering, 388, Article 114174, 2022.
[paper (open access)](https://doi.org/10.1016/j.cma.2021.114174)

* <i>Isogeometric discrete differential forms: Non-uniform degrees, Bezier extraction, polar splines and flows on surfaces.</i><br>
D. Toshniwal and T.J.R. Hughes.<br>
Computer Methods in Applied Mechanics and Engineering, 376, Article 113576, 2021.
[paper (open access)](https://doi.org/10.1016/j.cma.2020.113576)


* <i>Polynomial spline spaces of non-uniform bi-degree on T- meshes: Combinatorial bounds on the dimension.</i><br>
D. Toshniwal, B. Mourrain and T.J.R. Hughes.<br>
Advances in Computational Mathematics, 47, Article 16, 2021.
[paper (open access)](https://doi.org/10.1007/s10444-020-09829-4)


* <i>Counting the dimension of splines of mixed smoothness: A general recipe, and its applications to meshes of arbitrary topologies.</i><br>
D. Toshniwal and M. DiPasquale.<br>
Advances in Computational Mathematics, 47, Article 6, 2021.
[paper (open access)](https://rdcu.be/cdJ8x)

* <i>A general class of C<sup>1</sup> smooth rational splines: Applications to construction of exact ellipses and ellipsoids.</i><br>
H. Speleers and D. Toshniwal.<br>
Computer-Aided Design, 132, Article 102982, 2021.
[paper (open access)](https://doi.org/10.1016/j.cad.2020.102982)


* <i>The divergence-conforming immersed boundary method: Application to vesicle and capsule dynamics.</i><br>
H.Casquero, C. Bona-Casas, D. Toshniwal, T.J.R. Hughes, H.Gomez and Y.J.Zhang.<br>
Journal of Computational Physics, 425, Article 109872, 2021.
[paper (open access)](https://doi.org/10.1016/j.jcp.2020.109872)

* <i>Smooth multi-patch discretizations for Isogeometric Analysis.</i><br>
T.J.R. Hughes, G. Sangalli, T. Takacs and D. Toshniwal.<br>
Handbook of Numerical Analysis, 22, 2021.
[paper](https://doi.org/10.1016/bs.hna.2020.09.002)


* <i>Dimension of polynomial splines of mixed smoothness on T-meshes.</i><br>
D. Toshniwal and N. Villamizar.<br>
Computer Aided Geometric Design, 80, Article 101880, 2020.
[paper (open access)](https://doi.org/10.1016/j.cagd.2020.101880)

* <i>A Tchebycheffian extension of multi-degree B-splines: Algorithmic computation and properties.</i><br>
R.R. Hiemstra, T.J.R. Hughes, C. Manni, H. Speleers and D. Toshniwal.<br>
SIAM Journal on Numerical Analysis, 58(2), 1138-1163, 2020.
[paper](https://epubs.siam.org/doi/abs/10.1137/19M1263583)

* <i> Seamless integration of design and Kirchhoff-Love shell analysis using analysis-suitable unstructured T-splines.</i><br>
H. Casquero, X. Wei, D. Toshniwal, A. Li, T.J.R. Hughes, J. Kiendl and Y.J. Zhang.<br>
Computer Methods in Applied Mechanics and Engineering, 360, Article 112765, 2020.
[paper](https://www.sciencedirect.com/science/article/pii/S0045782519306577)

* <i>Multi-degree B-splines: Algorithmic computation and properties.</i><br>
D. Toshniwal, H. Speleers, R. Hiemstra, C. Manni and T.J.R. Hughes.<br>
Computer Aided Geometric Design, 76, Article 101792, 2020.
[paper](https://doi.org/10.1016/j.cagd.2019.101792)

* <i>Polynomial splines of non-uniform degree on triangulations: Combinatorial bounds on the dimension.</i><br>
D. Toshniwal and T.J.R. Hughes.<br>
Computer Aided Geometric Design, 75, Article 101763, 2019.
[paper](https://www.sciencedirect.com/science/article/pii/S0167839619300664),
[Macaulay2 package](https://dtoshniwal.github.io/Macaulay2/share/doc/simplicial_splines.html)

* <i>An isogeometric finite element formulation for phase fields on deforming surfaces.</i><br>
C. Zimmermann, D. Toshniwal, C.M. Landis, T.J.R. Hughes, K. Mandadapu and R.A. Sauer.<br>
Computer Methods in Applied Mechanics and Engineering, 351, 441-477, 2019.
[paper](https://www.sciencedirect.com/science/article/pii/S0045782519301513)

* <i>Blended B-spline construction on unstructured quadrilateral and hexahedral meshes with optimal convergence rates in isogeometric analysis.</i><br>
X. Wei, Y.J. Zhang, D. Toshniwal, H. Speleers, X. Li, C. Manni, J.A. Evans and T.J.R. Hughes.<br>
Computer Methods in Applied Mechanics and Engineering, 341, 609-639, 2018.
[paper](https://www.sciencedirect.com/science/article/pii/S004578251830344X)

* <i>Smooth cubic spline spaces on unstructured quadrilateral meshes with particular emphasis on extraordinary points: Geometric design and isogeometric analysis considerations.</i><br>
D. Toshniwal, H. Speleers and T.J.R. Hughes.<br>
Computer Methods in Applied Mechanics and Engineering, 327, 411-458, 2017.
[paper](https://www.sciencedirect.com/science/article/pii/S0045782517305303)

* <i>Multi-degree smooth polar splines: A framework for geometric modeling and isogeometric analysis.</i><br>
D. Toshniwal, H. Speleers, R. Hiemstra and T.J.R. Hughes.<br>
Computer Methods in Applied Mechanics and Engineering, 316, 1005-1061, 2017.
[paper](https://www.sciencedirect.com/science/article/pii/S004578251631533X)

* <i>High order geometric methods with exact conservation properties.</i><br>
R. Hiemstra, D. Toshniwal, R.H.M. Huijsmans and M. Gerritsma.<br>
Journal of Computational Physics 257, 1444-1471, 2014.
[paper](https://www.sciencedirect.com/science/article/pii/S0021999113006414)

* <i>A geometric approach towards momentum conservation.</i><br>
D. Toshniwal, R.H.M. Huijsmans and M. Gerritsma.<br>
Spectral and High Order Methods for Partial Differential Equations, Springer, Cham, 393-402, 2014.
[paper](https://link.springer.com/chapter/10.1007/978-3-319-01601-6_32)

* <i>The geometric basis of mimetic spectral approximations.</i><br>
M. Gerritsma, R. Hiemstra, J. Kreeft, A. Palha, P. Rebelo and D. Toshniwal.<br>
Spectral and High Order Methods for Partial Differential Equations, Springer, Cham, 17-35, 2014.
[paper](https://link.springer.com/chapter/10.1007/978-3-319-01601-6_32)



<h2 class="message" align="center">Other writings</h2>

* <i>Structure-Preserving Finite Element Methods.</i><br>
A. Palha and D. Toshniwal.<br>
European Research Community on Flow, Turbulence and Combustion, Bulletin 142, 2025. [link; please email me for access](https://www.ercoftac.org/publications/ercoftac_bulletin/bulletin-142/)

* <i>Guest editorial for special issue: Design for Advanced Manufacturing.</i><br>
Y.F. Zhao, S. Elgeti, J. Guest, C. McComb, J. Norato and D. Toshniwal.<br>
ASME Journal of Mechanical Design, 145, 010301, 2023.
[editorial](https://doi.org/10.1115/1.4056169)

* <i>Interactive design with smooth splines.</i><br>
D. Toshniwal.<br>
Observable.
[notebook](https://observablehq.com/@dtoshniwal/interactive-design-with-smooth-splines)

* <i>Isogeometric Analysis: Study of non-uniform degree and unstructured splines, and application to phase field modeling of corrosion.</i><br>
D. Toshniwal.<br>
PhD dissertation, The University of Texas at Austin, USA.
[thesis](http://dx.doi.org/10.26153/tsw/4799)
