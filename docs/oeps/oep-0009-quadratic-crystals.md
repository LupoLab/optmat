# OEP 9 — Second-order crystals: frames, the d tensor and one identity per crystal

| | |
|---|---|
| **OEP** | 9 |
| **Title** | Second-order crystals: frames, the d tensor and one identity per crystal |
| **Author** | Chris Brahms |
| **Drafting agent** | Opus 5.5 (2026-12-01); Opus 5.6 (2026-12-28: magnitudes, LBO's frame and signs, SEP 8's final interface) |
| **Status** | In progress |
| **Review status** | Reviewed |
| **Reviewers** | Chris Brahms (human); Opus 5.5 (AI); Fable 5.2 (AI); Opus 5.6 (AI); GPT-6 (AI) |
| **Type** | Feature |
| **Created** | 2026-12-01 |
| **Resolution** | Accepted 2026-12-29 by Chris Brahms in [#96](https://github.com/LupoLab/optmat/pull/96). Q1–Q5, Q7 and Q8 are settled as section 13 records; Q9 was resolved on 2026-12-01. Q6 is deferred to Phase 3, which checks the index order over the curated model's whole range. |
| **Requires** | [OEP 1](archive/oep-0001-propagation-interface.md): model identity, digests, overrides and the declared public surface |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | Opus 5.6 (AI), for Chris Brahms. Phase 1 on `feature/oep-0009-framework` ([#99](https://github.com/LupoLab/optmat/pull/99)); Phase 2 on `feature/oep-0009-bbo` ([#100](https://github.com/LupoLab/optmat/pull/100)); Phase 3 on `feature/oep-0009-lbo` ([#105](https://github.com/LupoLab/optmat/pull/105)) |
| **Manual pages** | {doc}`../second_order`; {doc}`../crystals`; {doc}`../data` (*Frames*); {doc}`../propagation` (*Second-order crystals*) |

## Part I — Proposal

### 1. Abstract

optmat curates the two principal indices of BBO as two unrelated models with two
digests, and nothing of second-order optics: no point group, no frame, no quadratic
tensor. solprop's SEP 8 propagates χ⁽²⁾ fields in uniaxial and biaxial crystals and
needs, from one call, a crystal's principal-axis permittivity models, its frame, a
constant conservative quadratic tensor in SI, and one identity that covers them all.
This OEP proposes:
- a **crystal record** that bundles the per-axis linear models with a signed frame;
- a new family of curated values, **second-order coefficients**, stored as their
  sources print them, with the source's own frame and convention;
- a **quadratic tensor model** built from named independent coefficients and the
  point group, in which a symmetry-forbidden zero, an unavailable coefficient and a
  deliberately neglected one are three distinct states;
- the **Kleinman-symmetric tensor** as a separate, named model derived from the data,
  with its departure from the data reported;
- a **crystal bundle** with one digest.

BBO is the first crystal and LBO the second. Success is judged by the checks of
section 8: the stored tensor is invariant under its point group, the unit and
convention factors are tested on worked examples, BBO keeps its pinned 800 nm type I
angle, and LBO reproduces its sources' phase-matching temperatures once its thermo-optic
data are curated. Whether an independent temperature check exists is settled in Phase 3
(section 5).

### 2. Motivation and scope

**The use case.** solprop's SEP 8 is final
([document](https://github.com/LupoLab/solprop/blob/main/docs/dev/seps/archive/sep-0008-quadratic-crystal-optics.md),
accepted 2026-12-18). It propagates χ⁽²⁾ fields in uniaxial and biaxial crystals with a
constant (dispersionless) tensor, and ships no coefficients: the user supplies the tensor
and the frame, and its worked examples use a labelled model tensor. The aim of this OEP is
that optmat supplies curated defaults, so that solprop builds a BBO or LBO crystal from
optmat alone and records one material in a run. SEP 8 §5.3 states what a crystal must
provide and expects the curated records from optmat.

**In scope:**
- the crystal record, its frames and its bundle identity, for any noncentrosymmetric
  point group whose residual freedom (4.3) the record fixes. The freedoms of $3m$ and
  $mm2$ are worked out here; others are worked out when a crystal needs them;
- a convention for labelling the axes of a biaxial crystal;
- the vocabulary for second-order coefficients and for coefficients measured relative
  to a reference crystal or component;
- the constant quadratic tensor model, its three entry states and its Kleinman
  derivation;
- BBO's frame and tensor, and LBO's frame, tensor and the thermo-optic data its
  noncritical phase-matching check needs.

**Not in scope, but not precluded:**
- frequency-dependent (Miller-type) d, and d(T): the stored coefficients keep their
  measurement wavelengths and temperatures, so a later model can use them;
- KTP, LiNbO₃ and other crystals: the machinery is general, their data are not
  curated here;
- index at an angle, eigenmodes, phase matching, walk-off and effective coefficients:
  solprop derives these. optmat does not publish an index-at-angle function as data.
  Measured phase-matching angles and temperatures are **validators**;
- monoclinic and triclinic crystals, whose dielectric axes rotate with frequency: the
  frame below is fixed and is refused for them;
- BBO's temperature dependence: Phase 3 brings the thermo-optic model form LBO needs,
  and BBO's dn/dT (Eimerl 1987; Kato et al. 2010) can follow as an ordinary addition;
- intrinsic χ⁽³⁾ of crystals, absorption, thermal expansion and damage.

### 3. Context

**What optmat has (as of `19aadc4`, optmat 0.10.0; unchanged for crystals on 2026-12-28):**
- BBO's two rays, `tamosauskas_2018/sellmeier_o` and `sellmeier_e`, 188–5201 nm, read
  as relative to room air at an assumed 20 °C and made absolute (TC-1095). They are two
  per-axis models with separate digests ({doc}`../crystals`).
- `data/materials.toml` gives each crystal its `optics` and `axes`. Biaxial crystals
  already use two different axis namings: KGW `n_p, n_m, n_g`, and KTP and Ga₂O₃
  `x, y, z`. No convention fixes their order or signs. LBO is not registered. Ga₂O₃'s
  registry entry notes that $\beta$-Ga₂O₃ is monoclinic, which the fixed frame proposed
  here would refuse (section 2). KGW's crystal system is recorded neither in the
  registry nor in any source in the library, so only KTP is a known precedent for the
  orthorhombic case.
- OEP 1 gave every model an identity with a digest
  ({doc}`identity <../identity>`). The silica nonlinear bundle
  (`optmat.solid.bundle`) is the precedent for one identity covering several models.
- `nonlinear_susceptibility` is a third-order quantity; nothing in the vocabulary is
  second order.

**Issues.**
- optmat [#28](https://github.com/LupoLab/optmat/issues/28), *Second-order nonlinear
  optics of crystals*: this OEP covers its indices, the d tensor and the conventions.
  It does not cover the third-order response or Miller dispersion, so #28 stays open
  when this OEP is final, with those two items.
- solprop [#1049](https://github.com/LupoLab/solprop/issues/1049) waits for this OEP's
  result: it replaces the model tensor in solprop's crystal tutorial and gallery with
  optmat's, and adds LBO.
- solprop [#293](https://github.com/LupoLab/solprop/issues/293): which of optmat's
  crystals solprop admits as built-in materials.
- solprop [#277](https://github.com/LupoLab/solprop/issues/277): spectral-domain
  responses that SEP 8 leaves open; Miller-type d would bear on it.

### 4. Theory

#### 4.1 The convention

In SI, with $E$ in V/m and $P$ in C/m²,

$$
P_i^{(2)} = \epsilon_0 \sum_{jk} \chi^{(2)}_{ijk} E_j E_k,
\qquad d_{ijk} = \tfrac12 \chi^{(2)}_{ijk},
$$

so $\chi^{(2)}$ and $d$ are in m/V (Boyd, Eqs. 1.5.22–1.5.23, p. 61, who calls the
factor ½ a historical convention). For SHG, $d_{ijk}$ is symmetric in $jk$ (Boyd,
p. 62). For sum- and difference-frequency mixing, intrinsic permutation symmetry
exchanges $j$ and $k$ only together with their frequencies. The constant model of this
OEP assumes the same $jk$-symmetric tensor for every process, which is part of its
dispersionless approximation. The tensor is contracted to $d_{il}$ with $l = 1, \dots, 6$ for $jk = xx, yy, zz, (yz, zy), (xz, zx), (xy, yx)$
(Boyd, Eqs. 1.5.24–1.5.25, p. 62). This is SEP 8 §4.1's canonical order. A published
value in pm/V is multiplied by $10^{-12}$ once, at the loader. The factor of two from
$d$ to $\chi^{(2)}$ is applied in one place, the tensor model. A separate factor of two
from the two orderings of distinct input fields belongs to the propagation code and is
not optmat's.

Each source states which of $d$ and $\chi^{(2)}$ it prints, and in which units. Where
it does not say, the record says so, and the reading is a register entry. It is never
guessed silently.

#### 4.2 Three frames

A second-order crystal needs three right-handed Cartesian frames, kept apart:

1. **The dielectric frame** $(x, y, z)$: the principal axes of the permittivity, in
   which a propagation code works. For a uniaxial crystal, $z$ is the optic axis, and
   the degenerate $x$ and $y$ are defined as the setting's $X$ and $Y$.
2. **The symmetry setting** $(X, Y, Z)$ of the point group: its principal or polar axis
   along $Z$, its mirrors and two-fold axes in fixed positions (4.3). A tensor's named
   coefficients ($d_{22}$, $d_{31}$, ...) belong to this frame. Most of the literature's
   labels belong here too, though not always (4.5).
3. **The crystallographic axes** $a, b, c$ of the unit cell, which are not Cartesian
   for a trigonal or hexagonal cell.

With $R$ the matrix whose columns are the setting's unit vectors in the dielectric
frame,

$$
d^{\text{diel}}_{ijk} = R_{ia} R_{jb} R_{kc}\, d^{\text{set}}_{abc}.
$$

All three indices rotate (SEP 8 §4.1). For orthorhombic and higher symmetry, $R$ is a
signed permutation with $\det R = +1$. Ordering the dielectric axes by index does not
fix their signs, and it need not put the polar axis along $z$ (4.5).

#### 4.3 Point groups and the forbidden entries

A tensor is invariant under its point group $G$ when
$d_{ijk} = R_{ia}R_{jb}R_{kc}\,d_{abc}$ for every $R \in G$. The invariant tensors form a
linear subspace. Its projector is the group average of $R\otimes R\otimes R$, acting on
the 18 contracted entries. An entry that the projector maps to zero for every input is
**forbidden by symmetry**.

The **directions** of the setting's axes are fixed once, for every group:
- the principal axis is $Z$;
- the mirror of $3m$, $4mm$, $6mm$ and $\bar 6m2$ is normal to $X$;
- the mirrors of $mm2$ are normal to $X$ and to $Y$;
- the two-fold axis normal to $Z$ of $32$, $422$, $\bar 42m$ and $622$ lies along $X$;
- the two-fold axes of $222$, and those of $23$, lie along $X$, $Y$ and $Z$;
- the $\bar 4$ axes of $\bar 43m$ lie along $X$, $Y$ and $Z$;
- the two-fold axis or the mirror normal of the monoclinic groups $2$ and $m$ is $Y$.
  These groups are listed for the tensor only: their crystals are refused by the frame
  (section 2).

In this setting the $3m$ tensor has $d_{22}$ allowed and $d_{11}$ forbidden, with
$d_{16} = d_{21} = -d_{22}$, $d_{24} = d_{15}$ and $d_{32} = d_{31}$, the standard $3m$
pattern. Boyd's general tables (Table 1.5.2 and Fig. 1.5.3, pp. 70–71) give the
patterns and the numbers of independent components: four for $3m$, five for $mm2$, two
for $\bar 42m$ and one for $\bar 43m$. Boyd's $3m$ matrix on p. 68 is already
Kleinman-reduced ($d_{31}$ where $d_{15}$ and $d_{24}$ stand), so it is not the pattern
cited here. $\bar 6m2$ with its mirror normal to $X$ allows $d_{22}$, $d_{21}$ and
$d_{16}$ only.

**Senses, and what a sign means.** The directions above leave the senses of the axes
open, and a sign depends on them.
- In $3m$ the mirror makes $+X$ and $-X$ equivalent.
- A rotation by π about $Z$ keeps the setting and reverses $Y$. It reverses $d_{22}$
  and leaves $d_{31}$, $d_{33}$ and $d_{15}$ unchanged.
- A rotation by π about $Y$ keeps the setting and reverses $Z$. It reverses $d_{31}$,
  $d_{33}$ and $d_{15}$ and leaves $d_{22}$ unchanged.
- So in $3m$ the sign of $d_{22}$ follows the sense of $+Y$, and the common sign of the
  other three follows the sense of the polar $+Z$. The **relative sign of $d_{31}$ and
  $d_{22}$ has a meaning only once both senses are tied to physical directions** of the
  crystal. The signs within $\{d_{31}, d_{33}, d_{15}\}$ are fixed by the setting alone.
- In $mm2$ a rotation by π about $X$ reverses $Z$ and every coefficient together, so all
  the relative signs are properties of the crystal, and only their common sign follows
  $+Z$.

**The residual freedom in general.** The proper rotations that map the group onto
itself (its normaliser in SO(3)), taken modulo the group, keep the setting and can change
the coefficients. They are what a record must fix:
- $3m$: the rotations by π about $Z$ and about $Y$ (their product, π about $X$, reverses
  every coefficient).
- $mm2$: the rotation by π about $X$, and the rotation by 90° about $Z$, which exchanges
  the two mirrors and so which axis is $X$.
- $\bar 42m$ (KDP, the usual reference crystal): the rotation by 90° about $Z$, which
  keeps the group and reverses $d_{14}$, $d_{25}$ and $d_{36}$.
- Groups with a single axis and no mirror or two-fold axis normal to it ($3$, $4$,
  $\bar 4$, $6$, $\bar 6$): any rotation about $Z$, so $X$ itself must be tied to a
  stated direction.

Each crystal record fixes every generator of its group's residual freedom, in one of two
ways:
- **by a physical property**, with its source. The piezoelectric standards do this
  [18, 19], and Banks et al. (p. 107) cite them for the optical setting of $3m$.
  - Both put $Z$ along $c$ and $X$ along an $a$ axis, the $a$ axes being normal to a
    mirror ([18] §1.8, pp. 1383–1384; [19] §3.2.5, p. 16): the setting of this OEP.
  - Both fix the senses of $3m$ by **piezoelectric** coefficients: $+Z$ so that the
    piezoelectric $d_{33}$ is positive, $+Y$ so that the piezoelectric $d_{22}$ is
    positive, $+X$ completing a right-handed frame ([18] §1.16, p. 1387, and Fig. 9,
    tourmaline, p. 1384; [19] Table 5, p. 18). A positive piezoelectric $d_{33}$ means
    that release of compression along $Z$ makes the $+Z$ face positive ([19] §3.5,
    pp. 21–22).
  - These are the piezoelectric strain coefficients (C/N), not the optical
    coefficients of this OEP, which share their labels. No source in hand relates the
    sign of any optical coefficient of BBO to its piezoelectric senses, so under this
    convention every optical sign of BBO is `unknown`.

  A sign is `measured` only if its source tied its sample to the same property;
- **by a coefficient's sign** (`convention`). For $3m$ the recommendation is $d_{22} > 0$
  for $+Y$ and $d_{31} > 0$ for $+Z$. Every prediction for a crystal described in that
  frame is then the same whichever way the senses run in a real boule. The physical
  question that remains, which of two inequivalent cuts a real crystal is, belongs to
  whoever marks the crystal, not to the data.

Phase 1's sense test runs over these generators.

A tensor is therefore **defined by its independent coefficients**: one named component
per dimension of the invariant subspace (for $3m$: $d_{22}, d_{31}, d_{33}, d_{15}$).
The other entries follow by symmetry. The named components must determine the tensor
uniquely; naming a forbidden component, or two tied ones ($d_{22}$ and $d_{21}$), is
refused.

#### 4.4 Kleinman symmetry and the conservative model

Intrinsic permutation symmetry exchanges the two input index–frequency pairs. Exchanging
an output index with an input index at unchanged frequencies is a further
approximation, Kleinman symmetry. For a real, dispersionless response it is required
for the response to be **conservative**: the polarisation then derives from a cubic
potential and no net energy is exchanged with the medium over a pulse (SEP 8 §4.1;
Armstrong et al. 1962; Boyd, Eqs. 1.5.21 and 1.5.26, pp. 61–62). Measured coefficients
need not obey it. For BBO, Shoji et al. give $d_{15}/d_{22} = 0.012$ and
$d_{31}/d_{22} = 0.018$ (p. 3), which Kleinman symmetry would make equal. The ratios
carry no stated uncertainty and correspond to 0.03 and 0.04 pm/V, so they suggest a
departure but do not establish one.

The conservative model is therefore **derived**, named, and never the stored data:
- the data tensor keeps the measured departures;
- the derived tensor is fully index-symmetric;
- the difference between them is reported per entry, not hidden.

The rule that joins unequal entries is a model decision (Q3). Two of the candidates average, and differ:
- the **permutation mean** averages $d_{ijk}$ over the six permutations of $ijk$. For
  $3m$ it gives $d_{15} = d_{31} = (2d_{15} + d_{31})/3$, since $d_{15}$ appears twice
  in the full tensor ($d_{xxz}$ and $d_{xzx}$) for once that $d_{31}$ does;
- the **pairwise mean** gives $(d_{15} + d_{31})/2$.

#### 4.5 What the sources in hand say about frames and signs

These readings were made for this draft in the group library. Refs. 4, 5 and 17 were
first read from their PDFs and re-checked against the library's copies on 2026-12-01.
Page numbers are the journals'. Each reading is registered when its record is
curated.

**BBO** ($\beta$-BaB₂O₄, space group R3c, point group $3m$):
- **Eimerl et al. 1987** (p. 3, Fig. 1) put $Z$ along the trigonal axis.
  - p. 7: they write that in R3c, "using the convention that the mirror plane is the
    two-axis", the allowed coefficients are $d_{11}, d_{31}, d_{33}, d_{15}$. That
    places the mirror normal to $y$.
  - Fig. 25's caption calls $x$ the normal to the mirror plane, contradicting p. 7.
  - They measure relative to KDP's $d_{36}$, impose Kleinman symmetry, and give no sign.
- **Shoji et al. 1999** and **Bache et al. 2013**, like Boyd, use $d_{22}$ with the mirror
  normal to $X$.
  - Bache (pp. 6–7) notes a persistent confusion in which the mirror was taken parallel
    to $X$ instead of perpendicular.
  - Nikogosyan 1991 (p. 361) is a review.
    - He lists Eimerl's paper (his ref. 2) among works using a "non-traditional"
      relation of the crystallographic and crystallophysical axes, which he writes
      $(Z \parallel c, m \parallel X)$. Their formulas convert to his by exchanging
      $d_{11}$ with $d_{22}$ and $\cos 3\phi$ with $\sin 3\phi$.
    - His own Eqs. 7–8 are those of $3m$ "with $d_{11} = 0$", in $d_{22}$. In $3m$ that
      puts the mirror normal to $X$, as in this OEP's setting (4.3).
  - Eimerl's $d_{11}$ is therefore the $d_{22}$ of this OEP's setting, up to a frame
    convention and a sign. Curating it needs a signed map from Eimerl's labels.
- **Shoji et al. 1999** measured $d_{22}$ absolutely, with a ±5 % accuracy:
  - 2.6 pm/V at 0.532 µm, 2.3 pm/V at 0.852 µm, 2.2 pm/V at 1.064 µm and 1.9 pm/V at
    1.313 µm (Table 2, p. 4; p. 3);
  - $d_{33}$, $d_{31}$ and $d_{15}$ only as ratios to $d_{22}$, at 1.064 µm (p. 3);
  - magnitudes only ("absolute magnitudes", p. 4), with no temperature stated.
- **The $d_{\text{eff}}$ form.** Klein (Eq. 1, p. 164), Shoji (Table 2), Bache (Eqs. 3–6,
  after Banks et al. 2002) and Nikogosyan (Eq. 7, with $d_{15}$ for $d_{31}$ under
  Kleinman symmetry) all write type I as
  $d_{31}\sin\theta - d_{22}\cos\theta\sin 3\phi$, with $\theta$ from $Z$ and $\phi$
  from $X$. This follows from the setting of 4.3:
  - take $\hat k = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta)$,
    $\hat o = (\sin\phi, -\cos\phi, 0)$ and
    $\hat e = (\cos\theta\cos\phi, \cos\theta\sin\phi, -\sin\theta)$;
  - the $3m$ tensor gives
    $P \propto (d_{22}\sin 2\phi,\ d_{22}\cos 2\phi,\ d_{31})$ for $E \parallel \hat o$;
  - so $\hat e \cdot P = d_{22}\cos\theta\,(\sin 2\phi\cos\phi + \cos 2\phi\sin\phi)
    - d_{31}\sin\theta = -(d_{31}\sin\theta - d_{22}\cos\theta\sin 3\phi)$.

  The overall sign follows the sense of $\hat e$ and does not matter. The sources'
  labels therefore name the same components as this setting. The form is unchanged by
  either reversal of 4.3, though, so agreeing with it **cannot fix a sign**.
- **Magnitudes from the 2026-12-28 search**, at 1.064 µm. Page numbers are those of the
  PDF or of the library's copy. Readings of [25]–[35] are from PDFs, and of [36] from the
  publisher's page; all are re-checked in the library when curated.
  - $|d_{22}|$: Shoji 2.2 pm/V ± 5 % (absolute); Eckardt [22] 2.16 pm/V (± 10 %); Alford
    and Smith [11] 2.24 pm/V (p. 4); Klein 2.11 ± 0.1 pm/V. They agree within their
    uncertainties. The older 1.6 pm/V is relative to KDP: Chen 1985 [20] by Maker
    fringes, Eimerl (p. 10) by a method not stated.
  - $|d_{31}|$: Shoji 0.04, Klein 0.26 ± 0.05 pm/V, and Chen 1985's ratio
    $(0.070 \pm 50\%)\,d_{22}$ (Eq. 6), which is 0.15 ± 0.08 pm/V for $d_{22} = 2.2$ pm/V.
    Shoji and Klein conflict; Chen lies between them and excludes neither (Q2).
  - Shoji and Kondo's 2009 table of recommended standards [33] (p. 6) keeps the 1999
    values: 2.6, 2.3, 2.2 and 1.9 pm/V for $d_{22}$, and 0.04, 0.04 and 0.03 pm/V for
    $d_{33}$, $d_{31}$ and $d_{15}$.
- **Signs.** By 4.3, the relative sign of $d_{31}$ and $d_{22}$ is meaningful only
  against stated senses of $+Y$ and $+Z$. Klein et al. 2003 is the one published
  measurement in hand that addresses it. Banks et al. (p. 109) also cite unpublished
  experiments (a personal communication) indicating $d_{22}/d_{31} < 0$, with the same
  question of senses. All four of their measurements are SHG of 1.064 µm,
  continuous-wave, with absolute conversion efficiency analysed for focused Gaussian
  beams (pp. 164–166).
  - $d_{\text{eff}}^{II} = 1.50 \pm 0.07$ pm/V in the $XZ$ plane gives
    $|d_{22}| = 2.11 \pm 0.1$ pm/V.
  - Type I in the $XZ$ plane, $0.10 \pm 0.02$ pm/V, gives $|d_{31}| = 0.26 \pm 0.05$
    pm/V.
  - Type I in the $YZ$ plane they measure as $1.76 \pm 0.08$ pm/V. Their values
    predict 2.04 pm/V for equal signs and 1.84 pm/V for opposite signs, hence opposite
    signs (p. 166; conclusions, p. 169).
  - At a fixed $\theta$ in the $YZ$ plane there are two inequivalent cuts,
    $\phi = 90°$ and $\phi = 270°$, whose $d_{\text{eff}}$ differ by the sign of the
    $d_{22}$ term. pp. 164–166 do not say how the senses of $+Y$ and $+Z$ of their
    samples were fixed. Their result therefore says which of the two cuts their $YZ$
    sample was, in their own axes. It fixes no relative sign against stated senses.
- **How firm the sign is.** This reading is this draft's own, not the paper's.
  - The inference rests on comparing absolute calibrations of different samples and
    geometries at the 5–10 % level: the $d_{22}$ term alone, 1.94 pm/V, already exceeds
    the measured 1.76 pm/V.
  - Their $d_{31}$ is also about seven times Shoji's: a ratio $d_{31}/d_{22}$ of 0.12,
    against Shoji's 0.018. An azimuth error of about 1° in the $XZ$ type I sample would
    add a $d_{22}$ term of the size of their whole $d_{31}$ signal. The paper does not
    discuss this.
  - Shoji's $d_{22}$ (2.2 pm/V at 1.064 µm) predicts Klein's type II value well:
    $2.2\cos^2 32.56° = 1.56$ pm/V against $1.50 \pm 0.07$. It predicts their $YZ$
    type I value poorly: 2.01 pm/V for opposite signs and 2.04 for equal signs, against
    $1.76 \pm 0.08$, about 13 % low.
  - No sign of $d_{31}$ relative to $d_{22}$ is therefore established against senses
    tied to the crystal. Under the coefficient convention of 4.3 it needs none: both
    signs are `convention`.
  - The signs that are physical in $3m$, those of $d_{33}$ and $d_{15}$ relative to
    $d_{31}$, are measured by no source found. A literature search on 2026-12-01
    (OpenAlex, citation lists, 30 papers read; 28 added to the library, not yet
    curated) found:
    - **No measurement.** $d_{33}$ enters no phase-matched BBO process. Chen et al.
      1985 [20] (p. 239) did not measure it, stating that it does not contribute to
      the effective coefficient; the "$d_{33} \approx 0$" later attributed to them
      means "not measured". Their $d_{13} = (0.070 \pm 50\%)|d_{11}|$ (Eq. 6, p. 240)
      and $d_{11} = \pm 4.10\,d_{36}$(KDP) (p. 240) carry no sense convention, which is
      why Roberts [21] (Table VI, p. 2069) and Lin et al. read opposite signs of
      $d_{31}$ relative to $d_{22}$ from the same paper. Eckardt et al. [22]
      (pp. 927–928) did not determine even that sign. Nakatani et al. [23] (p. 1289)
      state the relative sign of $d_{13}$ and $d_{33}$ was unknown. Ney et al. [24]
      measured signed electro-optic $r_{13}$ and $r_{33}$ (p. 1163) but related them to
      no $d$.
    - **Calculations split.** The same sign as $d_{31}$: Willand & Albrecht 1986
      (doi:10.1016/0030-4018(86)90146-x), Duan et al. 1999 (doi:10.1103/PhysRevB.59.369),
      Lin et al. 1999 and 2001 (doi:10.1103/PhysRevB.60.13380,
      doi:10.1088/0953-8984/13/23/201), Cheng et al. 2026
      (doi:10.1063/5.0336892). The opposite sign: Li 2021 and 2023
      (doi:10.1016/j.commatsci.2020.110185, doi:10.1016/j.commatsci.2023.112529), Yang
      et al. 2023 from a measured electron density (doi:10.1002/adom.202301897), Cheng
      et al. 2020 (doi:10.1021/acsami.9b20023) and 2026 (doi:10.1103/cm5x-7ry8). The
      papers show the sign is fragile: $d_{33}$ is 1–10 % of $d_{31}$, changes sevenfold
      with $k$-point sampling (Lin 1999), changes sign when Ba is cut out (Lin 2001),
      and comes from near-cancelling O terms (Yang 2023). These readings are from the
      PDFs, to be re-checked in the library when curated.
    - $d_{15}$ takes $d_{31}$'s sign in the conservative model, where Kleinman symmetry
      ties them. In the data tensor its sign is `chosen` to match.
    - $d_{33}$ therefore carries a `chosen` sign, which makes the tensor `provisional`
      (Q2). It is the same sign as $d_{31}$; the choice is stated, not
      evidenced. It changes no phase-matched process. It does matter for $eee$
      interactions, whose $d_{\text{eff}} = d_{22}\cos^3\theta\sin 3\phi +
      3d_{31}\sin\theta\cos^2\theta + d_{33}\sin^3\theta$ (Banks et al. [17],
      Table 5, p. 106): where the $d_{22}$ term vanishes ($\phi = 0$) the sign decides
      the result. With Shoji's ratios and 2.2 pm/V, at
      $\theta = 60°$, it is 0.047 pm/V for equal signs and −0.007 pm/V for opposite signs
      (this draft's arithmetic). The data and conservative tensors agree here, since the
      mixed term is $2d_{15} + d_{31}$, which the permutation mean preserves. Phase-mismatched and
      cascaded $eee$ terms in a full-tensor propagation (SEP 8) are affected likewise.
    - Banks et al. (p. 110) fitted $d_{33} = 1.7$ pm/V to the azimuthal dependence of
      type II third-harmonic generation. They state it "can range from 1 to 5 pm/V"
      with small errors in $d_{15}$ and the azimuth origin, and that Shoji's values,
      $d_{33} = 0.04$ pm/V included, give a nearly identical fit. Their fit therefore
      constrains neither the magnitude nor the sign of $d_{33}$.

**LBO** (LiB₃O₅, orthorhombic, point group $mm2$):
- **The frame.** The cell is $a = 8.447$, $b = 7.379$, $c = 5.140$ Å in $Pna2_1$, with $c$
  polar (Lin [8], p. 2).
  - The principal indices are $n_a < n_c < n_b$ (Lin, p. 2), so in the dielectric frame
    $x \parallel a$, $y \parallel c$ and $z \parallel b$. **The polar axis is the
    dielectric $y$, not $z$.** Chen 1989 [7] (Table 3, p. 3) tabulates
    $n_x < n_y < n_z$, with $n_y$ along the $2_1$ axis, at all 16 wavelengths from
    0.254 to 1.064 µm.
  - The coefficients are labelled in the crystallographic setting $1, 2, 3 = a, b, c$:
    $d_{31}$ is $P \parallel c$ with both fields along $a$, and $d_{32}$ is
    $P \parallel c$ with both fields along $b$ (Lin, Fig. 1, p. 3). Velsko [6] uses the
    same labels: his type I coefficient in the $xy$ plane is $d_{32}$, and his type II
    coefficient in the $yz$ plane is $d_{15}$ (Eqs. 6a–b, p. 7).
  - **Handedness.** $a, b, c$ is right-handed, so $x = a$, $y = c$, $z = b$ is
    **left-handed**, and solprop refuses it. The signed map is $x = +a$, $y = +c$,
    $z = -b$. The mirror normal to $b$ makes the reversal of $b$ immaterial: every
    coefficient is unchanged.
  - With $X, Y, Z = a, b, c$ this map gives, in the dielectric frame, $d_{21} = d_{31}$,
    $d_{23} = d_{32}$, $d_{22} = d_{33}$, $d_{16} = d_{15}$ and $d_{34} = d_{24}$, with
    the setting's labels on the right. It reproduces the published effective
    coefficients: $d_{32}\cos\phi$ (type I, $xy$), $d_{15}\cos\theta$ (type II, $yz$)
    and $d_{32}\sin^2\theta + d_{31}\cos^2\theta$ (type I, $xz$) (Dmitriev and
    Nikogosyan [34]).
- **Labels that cannot be trusted.** Values of $d_{31}$ and $d_{32}$ circulate exchanged.
  - Nikogosyan's 1994 review [30] (p. 5) prints Lin's and Velsko's pairs the other way
    round from the originals, beside $d_{\text{eff}}$ formulas in the original labels.
  - Roberts [21] uses $X = b$, $Y = a$, which exchanges them by definition.
  - Values are therefore taken only from the measuring papers.
- **Magnitudes** from 1.064 µm SHG, except Lin (1.079 µm SHG) and Alford and Smith (a
  parametric process, with the crystal at about 120 °C, p. 3). No correction for dispersion
  or temperature is applied. Values relative to KDP are scaled here by
  0.39 pm/V:

  | Source | Method | $\lvert d_{31}\rvert$ (pm/V) | $\lvert d_{32}\rvert$ (pm/V) | $\lvert d_{33}\rvert$ (pm/V) | $\lvert d_{15}\rvert$, $\lvert d_{24}\rvert$ (pm/V) |
  |---|---|---|---|---|---|
  | Lin 1990 [8], p. 2 | Maker fringes against KDP | 0.98 ± 9 % | 1.05 ± 12 % | 0.06 ± 10 % | 0.90 ± 22 %, 0.98 ± 20 % |
  | Zhang 2007 [25], pp. 3–5 | Maker fringes against KDP, corrected for multiple reflections | 0.96 ± 0.02 | 1.04 ± 0.07 | 0.06 ± 0.01 | — |
  | Alford and Smith 2001 [11], p. 9 | Parametric gain, absolute, 532 → 1550 + 810 nm | — | 1.04 ± 0.08 | — | — |
  | Velsko 1991 [6], p. 8 | Phase-matched SHG against KDP | — | 0.83 ± 0.06 | 0 ± 0.1 | 0.71 ± 0.05, — |
  | Velsko 1991 [6], p. 8 | Phase-matched THG against KDP | — | 0.85 ± 0.05 | 0 ± 0.1 | 0.76 ± 0.05, — |
  | Chen 1989 [7], p. 5 | Phase-matched SHG against BBO, scaled to KDP | — | 1.21 ± 0.18 | — | — |

  - Lin and Zhang are separate measurements, but share an author, the method and the KDP
    reference, so a common systematic error is possible. Alford and Smith's is independent
    of both and of KDP.
  - **Velsko's values are lower**, by about 20 % against Lin in both $d_{32}$ and $d_{15}$.
    Velsko (p. 8) calls the two sets consistent within uncertainty. For $d_{32}$, their SHG
    value is 2.1 to 2.3 combined standard deviations below Alford and Smith's and Zhang's,
    if the printed uncertainties are standard deviations.
  - **For Velsko:** their SHG and THG values agree, and the same plate method gave
    $d_{\text{eff}}$ = 2.04 pm/V for type I SHG in BBO (Table VI, p. 6), close to today's
    value. This argues against a general calibration error.
  - **Against:** their BBO THG value was about 17 % low, which they put down to a fogged
    surface (pp. 6–7). No similar cause is reported for LBO, and none found explains the
    difference.
  - Roberts's recommended set [21] (Table VI, p. 13), 0.67, 0.85 and 0.04 pm/V for
    $|d_{31}|$, $|d_{32}|$ and $|d_{33}|$ in the labels used here, sides with Velsko but is
    fitted mainly to their data (p. 12). It is not independent.
- **Relative signs.** All are properties of the crystal in $mm2$ (4.3).
  - $d_{31}$ and $d_{32}$ have **opposite signs**: measured by Lin from mixing fringes
    (Table II, p. 3), and found in every calculation read. The one exception in print, the
    calculated row of Table 3.8 of Chen et al. 2012 [32] (p. 21), disagrees with that chapter's own Table 3.13 and with its source, Chen
    1989 (Table 2, p. 2), and is taken as a misprint.
  - $d_{32}$ and $d_{15}$ have **opposite signs**, measured by Velsko: with equal signs the
    off-plane zeros are misplaced and the subsidiary maxima are about four times too large
    (p. 8). With Lin's result, $d_{15}$ has the sign of $d_{31}$, as Kleinman symmetry
    requires.
  - $d_{33}$ is **not settled**. Lin measured it opposite to $d_{31}$ (pp. 3–4), by an
    established method. A dipole model [29] agrees. Several recent first-principles
    calculations give the same sign as $d_{31}$ (Li et al. 2024 [36], and Li 2021 and
    Cheng 2026, cited above for BBO). Velsko
    (pp. 8–9) finds qualitative agreement with $d_{33} = 0$, and reports that the Fuzhou
    coefficients predict too small a subsidiary maximum and misplaced zeros; other
    magnitudes could cause the same. Digitising Lin's Fig. 4 for this draft did not decide
    it. The coefficient is small, 0.06 pm/V, and enters no phase-matched process
    in a principal plane.
- **The common sign** follows the sense of $+Z$. Etxebarria et al. [29] (p. 4) state that
  anomalous X-ray scattering cannot in practice fix LBO's absolute structure. No source
  found relates LBO's optical signs to a physical test of $+c$. The piezoelectric rule of
  4.3 is also the one Miller and Nordland [28] (p. 2) use to define absolute optical
  signs: $+z$ is the outward normal of the face that charges negative on compression.
- **Thermo-optic data.** Velsko's dn/dT (Table IV, Eqs. 2a–c) is linear over 20–65 °C.
  Riedel et al. 2014 (p. 12) point to Kato 1994 for LBO's thermo-optic relation
  (293–383 K) and to Eimerl 1987 for BBO's (293–353 K).
  - **Kato 1994 [9]** gives two relations. The linear one (Eq. 3) failed to reproduce his
    tuning points above about 110 °C, or 383 K, which is where Riedel's range ends. The
    second-order one (Eq. 4) was adjusted to data at higher temperatures. His own SHG
    points run from 20 to 320 °C (pp. 1–2).
  - **Kato et al. 2018 [10]** replaces both with a new linear relation (Eq. 1), used with
    the 1994 Sellmeier equations. It rests on angles measured from 20 to 200 °C and is
    stated for 0.266–1.908 µm (pp. 2–3). This is the pair Phase 3 proposes.
  - Gontijo et al. [31] measure noncritical phase matching of 1.064 µm SHG at 148.5 °C, with
    a thermocouple accurate to 0.5 °C (p. 2). It repeats a point the 2018 relation was
    fitted to (section 5).

#### 4.6 Coefficients measured relative to a reference

Two kinds of relative measurement occur:
- **against another crystal**: LBO relative to KDP's $d_{36}$ (Velsko, Lin), BBO
  relative to KDP (Eimerl);
- **against another component** of the same crystal: Shoji's $d_{33}/d_{22}$.

Each is stored **as its source prints it** (data rule 2):
- **A ratio**, where the source prints a ratio (Shoji's $d_{33}/d_{22}$), is a
  `second_order_coefficient_ratio`.
- **An absolute value**, where the source prints one already scaled by an assumed
  reference value, is a `second_order_coefficient` whose parameters name the reference
  and the value assumed.
  - Eimerl's $d_{11} = 1.6 \pm 0.4$ pm/V (p. 10) and Velsko's coefficients (pp. 6–7) both
    assume KDP's $d_{36} = 0.39$ pm/V.

An absolute value in the tensor configuration then follows from the printed value
rescaled by a curated reference value, or from a printed ratio times one. It is never
pre-multiplied by a remembered value. A KDP reference therefore needs its own source
record, and the 0.39 pm/V the sources assume is their choice, not a curated measurement.

**The reference scale** at 1.064 µm is consistent (Q7):
- Shoji et al. 1997 [26] (p. 12) obtain $d_{36}$(KDP) = 0.39 pm/V and $d_{11}$(quartz) =
  0.30 pm/V from their own absolute $d_{33}$ of LiNbO₃ and measured ratios to it;
- Eckardt et al. [22] measure 0.38 pm/V for KDP by absolute phase-matched SHG, to 10 %;
- Jerphagnon and Kurtz [27] (p. 4) measure $d_{36}$(KDP)/$d_{11}$(quartz) = 1.30 ± 0.06,
  which takes 0.30 to 0.39 pm/V;
- Eimerl's review of KDP [35] (p. 18) averages conversion experiments to 0.39 ± 0.01 pm/V.

### 5. Primary sources and data

| Ref. | Source | In hand | Use |
|---|---|---|---|
| [1] | Eimerl et al. 1987 | Library (not yet curated) | BBO structure and axes; dn/dT (Table IV, 20–80 °C); d relative to KDP, a check |
| [2] | Shoji et al. 1999 | Library (not yet curated) | BBO $d_{22}$ absolute at four wavelengths; $d_{31}, d_{33}, d_{15}$ as ratios at 1.064 µm. **The BBO default** |
| [3] | Bache et al. 2013 | Library (not yet curated) | BBO frame convention and the trail to sign measurements; not a source of values |
| [4] | Klein et al. 2003, *Opt. Mater.* **22**, 163 (not yet curated) <!-- codespell:ignore mater --> | Library | BBO $d_{22}$ and $d_{31}$ magnitudes, absolute at 1.064 µm; the only published sign evidence, inconclusive against stated senses (4.5); held-out $d_{\text{eff}}$ validators |
| [5] | Nikogosyan 1991, *Appl. Phys. A* **52**, 359 (not yet curated; a review, not a data source) | Library | The two BBO axis conventions and their conversion, a lead only |
| [16] | Kato, Umemura and Mikami 2010, doi:10.1117/12.841913 (not yet curated) | Library | BBO Sellmeier and thermo-optic formulas, with temperature-dependent phase-matching angles; BBO's temperature dependence, outside this OEP's phases (section 2) |
| [17] | Banks et al. 2002, *J. Opt. Soc. Am. B* **19**, 102 (not yet curated) | Library | Second-order $d_{\text{eff}}$ for the uniaxial classes under Kleinman symmetry (Tables 2–5, pp. 105–106; Tables 6–10 are third-order), the source Bache cites; the IRE/IEEE $3m$ setting (p. 107); a check on the setting, not a source of values |
| [18] | IRE, Standards on Piezoelectric Crystals, 1949 | PDF (not in the library) | The $3m$ setting, and its senses by positive piezoelectric $d_{33}$ and $d_{22}$ (§1.8, §1.16, Fig. 9) |
| [19] | ANSI/IEEE Std 176-1987, withdrawn | PDF (not in the library) | The same rules restated (§3.2.5, Table 5, §3.5) |
| [20] | Chen et al. 1985, *Sci. Sin. Ser. B* **28**, 235 (not yet curated) | Library (no DOI) | The original BBO coefficients: $d_{13}/d_{11}$ (in its labels) and the magnitude of $d_{11}$, without a sense convention; $d_{33}$ not measured |
| [21] | Roberts 1992 (not yet curated) | Library | Frame conventions; BBO in the IEEE frame with $d_{31}$ the same sign as $d_{22}$ (Table VI), read from [20] |
| [22] | Eckardt et al. 1990 (not yet curated) | Library | Magnitude of $d_{22}$, 2.2 pm/V; the sign of $d_{31}$ relative to $d_{22}$ not determined |
| [23] | Nakatani et al. 1988 (not yet curated) | Library | BBO electro-optic magnitudes; relative sign of $d_{13}$ and $d_{33}$ stated unknown |
| [24] | Ney et al. 2000 (not yet curated) | Library | Signed electro-optic $r_{13}$, $r_{33}$; no link to $d$ |
| [6] | Velsko et al. 1991 | Library (not yet curated) | LBO axes, indices, dn/dT, d relative to KDP; a check |
| [7] | Chen et al. 1989, doi:10.1364/JOSAB.6.000616 (not yet curated) | Library | LBO axes and original characterisation |
| [8] | Lin et al. 1990, doi:10.1063/1.345765 (not yet curated) | Library | LBO Maker fringes relative to KDP, relative signs |
| [9] | Kato 1994, doi:10.1109/3.362711 (not yet curated) | Library | LBO Sellmeier equations at 20 °C (Eq. 2), and two thermo-optic relations: linear (Eq. 3) to about 110 °C, second-order (Eq. 4) above |
| [10] | Kato, Grechin and Umemura 2018, doi:10.1088/1555-6611/aac9df (not yet curated) | Library | LBO linear thermo-optic dispersion (Eq. 1), 0.266–1.908 µm, from data at 20–200 °C, paired with Eq. 2 of [9] |
| [11] | Alford and Smith 2001, doi:10.1364/JOSAB.18.000524 (not yet curated) | Library | BBO and LBO d against wavelength: a check on the constant model's reference choice, and the basis of later Miller scaling |
| [12] | Tamošauskas et al. 2018 | Curated | BBO's rays (TC-1095) |
| [13] | Riedel et al. 2014 | Library (not yet curated) | Pointer to thermo-optic sources, not a source of values |
| [14] | Boyd 2020 | Library (not yet curated) | Convention, contraction, Kleinman symmetry, $3m$ pattern |
| [15] | Armstrong et al. 1962 | Library (not yet curated) | Permutation symmetry and energy exchange |
| [25] | Zhang et al. 2007 (not yet curated) | PDF; library copy in preparation | LBO $d_{31}, d_{32}, d_{33}$ relative to KDP. **The LBO default** (Q5) |
| [26] | Shoji et al. 1997 (not yet curated) | PDF; library copy in preparation | $d_{36}$ of KDP and $d_{11}$ of quartz on an absolute scale. **The reference** (Q7) |
| [27] | Jerphagnon and Kurtz 1970 (not yet curated) | PDF | KDP, ADP and quartz ratios; a check on the scale |
| [28] | Miller and Nordland 1970 (not yet curated) | PDF | The definition of an absolute optical sign |
| [29] | Etxebarria et al. 2007 (not yet curated) | PDF | LBO's absolute structure; a dipole model of its signs |
| [30], [32] | Nikogosyan 1994; Chen et al. 2012 | PDF | Reviews, not data sources; registered for their label and sign errors |
| [31] | Gontijo et al. 1994 (not yet curated) | PDF | LBO noncritical phase-matching temperature; a reproduction check, not independent of [10]'s fit |
| [33] | Shoji and Kondo 2009 (in Japanese) | PDF | Recommended standards by the authors of [2] and [26]; a cross-check |
| [34] | Dmitriev and Nikogosyan 1993 | PDF | LBO $d_{\text{eff}}$ formulas, a check on the frame map |
| [35] | Eimerl 1987, *Ferroelectrics* | PDF | Review of KDP's $d_{36}$; a check |
| [36] | Li et al. 2024 | Publisher's page | Calculated LBO signs |

The DOIs of [4], [5], [7]–[11] and [17] were checked against Crossref on 2026-12-01
(title and authors match). The papers are in the group library; their content is checked
there when each is curated.

**Vocabulary.** A new family, `second_order` (directory `data/values/second_order/`),
with four quantities. Two are inputs to a tensor:

- **`second_order_coefficient`**: one contracted component as the source prints it.
  - Units: pm/V, m/V, or esu with its conversion stated.
  - Abscissa: `wavelength`, the fundamental of an SHG measurement, or `none` with the
    interaction's wavelengths as parameters.
  - Required parameters:
    - `component`, in the source's own labels (`d22`);
    - where the printed value was scaled by an assumed reference, `reference_material`,
      `reference_component` and `reference_value` (as printed);
    - `frame`, the id of one of the record's source frames (below);
    - `convention`, `d` or `chi2`;
    - `process`, one of `shg`, `sfg`, `dfg` or `opa`;
    - `sign`, one of `measured`, `convention` or `unknown`, relative to the senses the
      source frame states (4.3). `chosen` is a status of the tensor, never of a source.
- **`second_order_coefficient_ratio`**: one component over a reference.
  - Abscissa: `wavelength`, as above (Shoji's ratios are at 1.064 µm), or `none`.
  - Required parameters: `component`, `frame`, `process`, `reference_material`,
    `reference_component`, `reference_frame` and `sign`.
  - `reference_wavelength` is required where the reference was measured at another
    wavelength.
  - The reference may be the same material (Shoji's ratios) or another (KDP).

Two are observables, curated so that validators have a record, a page and an uncertainty
like any other number. optmat already does this for gases (`phase_match_density`). They are
never inputs to a tensor:

- **`effective_second_order_coefficient`**: a measured $|d_{\text{eff}}|$.
  - Units: pm/V or m/V. Abscissa: `none`.
  - Required parameters: `process`; `wavelengths`, those of the interacting waves;
    `interaction`, the polarisation of each wave (`ooe`, or the principal axes for a
    biaxial crystal); `frame`; the direction `theta` and `phi` in that frame, or `plane`
    and one angle; `temperature`; and `walk_off`, whether the printed value includes it.
  - The reference parameters of `second_order_coefficient`, where the value was scaled.
- **`phase_matching_temperature`**: the temperature at which a stated direction is
  phase-matched.
  - Units: K or °C, converted once. Abscissa: `none`.
  - Required parameters: `process`, `wavelengths`, `interaction`, and the direction.
  - Only measured temperatures are curated. A calculated column beside them (Kato 1994
    Table II, Kato et al. 2018 Table 1) is not an observation and is used only to check an
    implementation.

The tensor builder accepts the first two quantities only, and refuses the others by name.

The dataset validator today checks `process` against the third-order `PROCESSES` and
`convention` against the third-order `CONVENTIONS` whenever a quantity requires them
(`optmat.datasets`). The vocabulary gains `SECOND_ORDER_PROCESSES` and
`SECOND_ORDER_CONVENTIONS`, and the validator picks the set by the quantity's family.
The third-order sets stay as they are.

**Source frames.** A source record that prints second-order coefficients declares each
frame it uses, as a `[[frames]]` table. Each table holds:
- the source's own axis labels;
- the page that defines them;
- the signed map of its axes onto optmat's symmetry setting of that point group, with
  its register entry;
- how the source fixes the senses of its axes against the crystal, or that it does not.

Where the source does not define its frame, that is recorded, and the map is a register
decision.

**The crystal record**, `data/solid/crystals/<material>.toml`, one per crystal, holds:
- the point group, which also goes into `materials.toml`, as part of what a material is;
- the frame: the setting–dielectric map, the crystallographic map (or, for a
  non-orthogonal cell, a note with its source), and, for a biaxial crystal, the index
  order that labels its axes, with the wavelength and temperature where it holds;
- the linear model of each dielectric axis, by name;
- for each independent coefficient, one of:
  - **value**, the dataset or datasets it comes from and the rule that turns them into
    one number (a wavelength, a ratio times a reference);
  - **neglected**, with its reason and register entry;
  - **unavailable**, with its register entry;
- for each value, its **sign status** against the record's senses:
  - `measured`;
  - `convention`: the sense is defined by this coefficient's sign;
  - `chosen`: a sign adopted without a measurement, with its register entry;
  - `unknown`: such a coefficient cannot enter the tensor until a sign is chosen;
- how each generator of the residual freedom is fixed (4.3);
- the name of the Kleinman rule.

**Statuses.** These follow OEP 1:
- The tensors are `quadratic_tensor` identities and the bundle a `crystal_bundle`.
- A tensor is `validated` only when every value has a `measured` or `convention` sign
  and a stated uncertainty.
- Otherwise it is `provisional`, with a reason naming each `chosen` sign or missing
  uncertainty and its register entry. Shoji's ratios state none, so Phase 2's BBO
  tensor will be `provisional`.
- The bundle takes the least trusted status of its parts.
- A bundle with no usable tensor (Phase 1's BBO) is `provisional`, its reason saying
  that no quadratic tensor is curated. Its tensor accessors raise.

**Validators.** These are held out of everything above:
- BBO, regression only: the pinned type I SHG angle of 800 nm, 29.23°
  (`tests/solid/test_crystals.py`). It is not independent, since Tamošauskas et al.'s
  nominal cut was itself computed (TC-1095).
- BBO's tensor (Phase 2): Klein et al.'s absolute $d_{\text{eff}}$ values at 1.064 µm,
  held out of the Shoji-based default. These are type II 1.50 ± 0.07 pm/V, type I in
  $XZ$ 0.10 ± 0.02 pm/V and type I in $YZ$ 1.76 ± 0.08 pm/V.
  - Two disagreements are expected and registered:
    - in $YZ$, about 13 % (4.5);
    - in $XZ$, where $|d_{31}| \sin 22.88°$ is 0.015 pm/V from the data tensor and
      0.012 pm/V from the conservative one, about a seventh and an eighth of Klein's.
  - Klein's $d_{22}$ and $d_{31}$ are derived from these same $d_{\text{eff}}$ values,
    so the two are never counted as independent. If the default takes Klein's $d_{31}$
    (Q2), the $XZ$ value is no longer held out.
- LBO's phase-matching temperatures (Phase 3). Each observation is one of three kinds, and
  the comparison says which:
  - **Calibration.** Kato et al. 2018 (pp. 2–3) built their relation from their own angles
    and those of Nikitin (Figs. 1–3), the data of Kato 1994's Tables I and II, and the
    149 °C point of type I SHG at 1.0642 µm, to which $dn_y/dT$ and $dn_z/dT$ were
    adjusted. None of these tests the relation.
  - **Reproduction.** The 148–151 °C values for that same process, Gontijo's 148.5 °C [31]
    included, repeat the fit target. They repeat one point, count once, and say nothing
    about predictive accuracy.
  - **Candidates for an independent check.** Kato et al.'s Table 1 (p. 4) lists
    observations that are not in Kato 1994's Table II: type I SHG at 1.0470, 1.206, 1.252
    and 1.46 µm, type II SHG at 1.30 and 1.342 µm, and SFG of 1.444 + 1.080 and
    1.5880 + 0.8002 µm. They come from a compilation (Nikogosyan 2005), without
    uncertainties.
  - **None is established as independent yet.** Phase 3 traces each candidate to its
    original paper, and records its uncertainty and whether it entered either fit, before
    any comparison is run. If none survives, LBO's temperature dependence is `provisional`
    and the record says why.
  - One known failure is kept in the list: for 1.5880 + 0.8002 µm the paper calculates
    101.6 °C against 135 °C observed, and excepts it.
  - **The paper's calculated column is not fully reproduced by its own formulas.** Eq. 2 of
    [9] at 20 °C with Eq. 1 of [10], the printed coefficients, and
    $\lambda_3 = \lambda_1\lambda_2/(\lambda_1 + \lambda_2)$, give all 14 calculated
    temperatures of Table 1 with these residuals (recomputed minus printed): at most
    0.54 °C for the seven type I SHG rows (1.206 µm) and 0.27 °C for the three type II
    rows (1.342 µm), but −9.2, −10.6, −1.1 and +5.5 °C for the SFG rows 1.9079 + 1.0642,
    1.444 + 1.080, 1.1351 + 1.0642 and 1.5880 + 0.8002 µm. Two separate evaluations agree.
    The cause is not known. Phase 3 registers the residuals, and unexplained SFG rows stay
    out of any assessment of accuracy.
  - Velsko's Table III gives only computed room-temperature wavelengths, not measurements.
- LBO's tensor (Phase 3): Alford and Smith's absolute $d_{32}$, 1.04 ± 0.08 pm/V, and
  Velsko's plate values of $d_{\text{eff}}$ (Table VIIIa, p. 8). Alford and Smith's value
  also supports the choice of default (Q5), so it is a consistency check, not held-out
  evidence. The default is expected to exceed Velsko's plates, which are registered
  disagreements. With $\theta$ measured from $c$, at Velsko's measured angles (Table VII),
  and no walk-off (their Eqs. 6a–b):

  | Plate, fundamental 1.064 µm | $d_{\text{eff}}$ | Conservative, magnitude (pm/V) | Data, magnitude (pm/V) | Velsko, magnitude (pm/V) | Excess, conservative / data |
  |---|---|---|---|---|---|
  | SHG type I, $xy$ | $d_{32}\sin 78.7°$ | 1.02 | 1.02 | 0.82 ± 0.06 | 24 % / 24 % |
  | SHG type II, $yz$ | $d_{15}\sin 70.1°$ | 0.90 | 0.85 | 0.68 ± 0.05 | 33 % / 24 % |
  | THG type I, $xy$ | $d_{32}\sin 52.8°$ | 0.83 | 0.83 | 0.67 ± 0.04 | 24 % / 24 % |
  | THG type II, $yz$ | $d_{15}\sin 46.8°$ | 0.70 | 0.66 | 0.55 ± 0.03 | 27 % / 19 % |

  The conservative tensor has $|d_{15}| = |d_{31}| = 0.96$ pm/V, the data tensor Lin's
  0.90 pm/V. The library's readings of Velsko's Tables VII and VIII differ in places, so the
  cells used here are confirmed on the page at curation.
- The relative magnitudes of the tensor's coefficients against the independent
  relative measurements. Eimerl's internal bounds ($|d_{31}/d_{11}| < 0.05$ in his
  labels) need no reference crystal (Phase 2). Comparisons through KDP ([1], [6], [8])
  wait for the curated reference (Phase 3).

**Uncertainty.**
- Each coefficient carries its source's stated uncertainty and level. Where a ratio has
  no stated uncertainty (Shoji's), that is recorded, not invented.
- The derived conservative tensor states its departure from the data as part of its
  uncertainty.
- The constant model's reference wavelength is a stated choice. Shoji's $d_{22}$ falls
  by about 25 % from 0.532 to 1.313 µm, which bounds what a constant model can claim
  over that range.

### 6. Proposed interface

```text
from optmat.solid.crystal import crystal_bundle

bbo = crystal_bundle("BBO")
bbo.identity                 # one digest over frame, axis models and tensors
bbo.frame.point_group        # "3m"
bbo.frame.setting_to_dielectric   # 3x3 signed rotation R (4.2)
bbo.frame.axis_names         # ("o", "o", "e"): the model of each dielectric axis
bbo.frame.crystallographic   # signed map to a, b, c, or the note for a hexagonal cell
bbo.frame.senses             # how each generator of the residual freedom is fixed (4.3)
bbo.axis_models              # (Model, Model, Model), dielectric x, y, z
bbo.principal_permittivity(lam)   # (..., 3), dielectric x, y, z, at bbo.temperature
bbo.temperature              # K: the temperature the axis models are evaluated at
bbo.at_temperature(T)        # the bundle with every axis model at T (K); raises where
                             # a model has no temperature dependence (BBO today)
bbo.validity                 # the joint wavelength intervals (m) and temperature
                             # interval (K); for BBO today the single point 293.15 K

bbo.data                     # QuadraticTensor: the data, unsymmetrised, setting frame
bbo.data.states              # 3x6: forbidden | value | neglected | unavailable
bbo.data.coefficients        # each with value, uncertainty, sign status, wavelengths,
                             # T, method, source
bbo.conservative             # QuadraticTensor: Kleinman-derived, named rule
bbo.departure                # data.d - conservative.d, m/V
bbo.dielectric_d("conservative")    # 3x6, m/V, in the dielectric frame ("data" too)
bbo.dielectric_chi2("conservative") # 2 d, full 3x3x3, m/V, dielectric frame
bbo.source("conservative")   # one line: citations, reference wavelength, sign statuses,
                             # bundle digest
```

- **Handoff to solprop.** SEP 8's `CrystalMedium` takes three per-axis models, a 3×6
  tensor in m/V in the same right-handed principal frame, its `form`, a `source`, and a
  `symmetry_tolerance` with no default. No new solprop interface is needed, but the models
  must be adapted, and the way it is done matters:

  ```text
  from solprop.crystal import CrystalMedium
  from solprop.physdata.glasses import OptmatGlass

  adapted = {}
  for m in bundle.axis_models:
      if id(m) not in adapted:            # one wrapper per model object
          adapted[id(m)] = OptmatGlass.from_model(m)
  medium = CrystalMedium(
      permittivity=tuple(adapted[id(m)] for m in bundle.axis_models),
      chi2=bundle.dielectric_d("conservative"), form="d",
      source=bundle.source("conservative"), symmetry_tolerance=1e-12)
  ```

  - `CrystalMedium` accepts solprop's index models only, so each optmat model is wrapped
    with `OptmatGlass.from_model`.
  - **One wrapper per model object**, cached by identity and not by digest. solprop reads the optic class from object identity.
    Two wrappers of the same ordinary model make BBO biaxial, without an error, and lose
    its exemption from the degeneracy check. `CrystalMedium.uniaxial` states the uniaxial
    case directly.
  - The bundle guarantees that `axis_models` repeats one object where two axes share a
    model, also after `at_temperature` and `with_parameters`.
  - **The bundle digest travels in `source`**, which ends with it. A run then records the
    bundle's identity beside the digests of its axis models.
  - SEP 8 refuses a tensor that departs from full index symmetry by more than the
    tolerance, so the conservative tensor is the one to pass; 1e-12 suits a tensor
    symmetric to rounding. Passing LBO's data tensor with `symmetrise=True` would give a
    different one (Q3).
  - The integration test belongs to solprop, which depends on optmat and not the reverse.
    It asserts that BBO is uniaxial and LBO biaxial, and that `source` carries the expected
    digest, also after an override.
- **Errors.** `d`, `chi2` and the dielectric accessors raise `DataError` while any
  coefficient they depend on is unavailable or of unknown sign. The states and the frame are still readable, so a code can report what
  is missing.
- **Overrides** follow OEP 1:
  - `QuadraticTensor.with_parameters(coefficients=...)` gives a `user` tensor;
  - `CrystalBundle.with_parameters(axis_models=..., data=...)` gives a `user`
    bundle whose identity records the change and the curated digest in `base`. A
    replaced model or tensor is recorded in `modified` by its own digest. The silica
    bundle declares no inputs, so this is new;
  - `CrystalBundle.from_parts(frame, axis_models, data, rule)` builds a bundle for a
    crystal optmat does not curate, checked the same way. This is the route for SEP 8's
    core, in which the user supplies the tensor and the frame.
- **Refused:**
  - mixing the axis models of another material, or a tensor of another point group;
  - a left-handed frame;
  - a tensor whose named coefficients do not determine it;
  - monoclinic and triclinic crystals.
- **The existing interface is unchanged.** `default_model("BBO", "o")` still gives the
  ordinary ray.

### 7. Implementation strategies

**Where it belongs.** It goes in `optmat.solid`:
- `point_groups`, the groups and their projectors;
- `quadratic`, the coefficient and the tensor model;
- `crystal`, the frame and the bundle.

Only the vocabulary and the material's point group go into the core. The point-group
machinery moves to the core only when a second medium needs it (AGENTS.md, *A new
medium*).

**What Phase 1 must show under the gate.** An exploratory prototype of these modules was
written while drafting. It is not evidence for this proposal; Phase 1 rebuilds the
modules and must show the following:
- the invariant projector reproduces the forbidden patterns and the counts of
  independent components;
- naming independent coefficients determines the tensor;
- the three states and the forbidden zero stay distinct, and `d` refuses an
  unavailable coefficient;
- the Kleinman derivation is fully symmetric and reports its departure;
- an $mm2$ tensor rotated into a frame whose polar axis is $y$ stays invariant under
  the rotated group;
- a bundle's digest changes when any part changes;
- each reversal of 4.3 reverses exactly the coefficients it names.

**Options for storing the tensor:**
- **(A) The full 3×6 array in the dielectric frame**, the form
  SEP 8 takes. It is simple to consume. But it stores tied entries twice, cannot tell a
  forbidden zero from a neglected one without a parallel mask, and puts the
  literature's labels through a frame change before anyone can check them.
- **(B) Named independent coefficients in the symmetry setting, plus the frame map.**
  This is recommended. The data stay in the labels the papers use, symmetry is
  enforced by construction, and the three states are per coefficient. The bundle
  still delivers (A) in the dielectric frame.
- **(C) A full $d_{ijk}$ tensor from a fit to all measured effective coefficients.**
  Deferred. It belongs with Miller-type dispersion, when there are enough data to fit.

**Options for the biaxial axis convention:**
- **(A) Dielectric axes labelled by index order**, $n_x < n_y < n_z$ at a stated
  wavelength and temperature, with the setting map and its signs recorded per crystal.
  This is recommended. It is what Velsko et al. use for LBO and what a propagation code
  needs: a stable dielectric labelling, independent of the tensor's labels.
- **(B) Dielectric axes labelled to match the tensor's setting** (the polar axis is $z$).
  Rejected: then $n_x < n_y < n_z$ fails for LBO, and the labels change with the
  material's symmetry instead of its optics.
- **Registry axis names.** The registry keeps its existing axis names (KGW's
  `n_p, n_m, n_g`; KTP's `x, y, z`). The frame's `axis_names` maps them onto the
  dielectric $x, y, z$, so neither needs renaming. For LBO, `x, y, z` is recommended.

**Temperature.** `FormulaModel.at_temperature` exists only for the
`n2_sellmeier_temperature` form, which gives $n(\lambda, T)$ jointly. Kato's LBO
relations, and Eimerl's and Kato's for BBO, give a Sellmeier at one temperature and a
separate $dn/dT(\lambda[, T])$. Such a fit is
integrated from its declared temperature.
- **(A) A thermo-optic model form** holds a base dispersion model at its temperature
  $T_0$ and a thermo-optic relation. It gives
  $n(\lambda, T) = n(\lambda, T_0) + \int_{T_0}^{T} (dn/dT)\,dT'$, and its qualified
  temperature interval is that of the relation. It needs its own source records and its
  own `EVALUATION_VERSION`. This is recommended, in Phase 3 for LBO.
- **(B) Only joint $n(\lambda, T)$ formulas.** Rejected: the sources LBO needs do not
  give one.

Until (A) exists, a bundle's `temperature` is its models' stated temperature, and
`at_temperature` raises for any other.

**Data format.** These are new:
- the family and its four quantities;
- `[[frames]]` in source records;
- the crystal record.

The loader converts pm/V to m/V once, and checks that every source frame named by a
dataset is declared.

**Cost.** Negligible: 18-dimensional linear algebra once per tensor, cached.

**Dependencies.** None new.

### 8. Verification and validation

| Check | Quantity | Tolerance and why |
|---|---|---|
| Point-group invariance | Stored and derived tensors under every element of the declared group, in the setting and, rotated, in the dielectric frame | Rounding only (1e-12 relative), as the operations are exact signed permutations or rotations by multiples of 60° |
| Forbidden entries | Every entry the projector forbids is exactly zero, and its state is `forbidden` | Exact |
| Projector | Idempotent; the counts of independent components for every listed group agree with Boyd's tables (Table 1.5.2 and Fig. 1.5.3, pp. 70–71) | Exact counts |
| Senses | Each sense reversal of 4.3 maps the setting onto itself and reverses exactly the coefficients 4.3 names | Exact |
| Units | A coefficient printed in pm/V reaches the model × 1e-12 | Exact |
| d versus χ⁽²⁾ | Worked example: a field along $Y$ in $3m$ gives $P_Y = 2\epsilon_0 d_{22}E^2$ | Rounding |
| Kleinman | The derived tensor is invariant under all six permutations of $ijk$, and the reported departure equals data minus derived | Rounding |
| Source frames | Each source's coefficients mapped into the setting reproduce the source's own $d_{\text{eff}}$ expressions at sampled angles, used as printed: Eimerl Eqs. 17–18, p. 11; Shoji's type I and II expressions in Table 2, with their $\theta + \rho$ | Rounding; a failure means a wrong map |
| BBO linear | The 800 nm type I angle stays 29.226° (`tests/solid/test_crystals.py`); a regression pin, not an independent check | As pinned now |
| BBO tensor | The coefficients transcribed from Shoji's Table 2 and text; the ratios against Eimerl's internal bounds, which need no reference crystal | Transcription exact; agreement judged against the stated uncertainties, any disagreement registered |
| BBO $d_{\text{eff}}$ | Klein et al.'s three absolute $d_{\text{eff}}$ values at 1.064 µm, from the data and conservative tensors, each named | Against their stated uncertainty. Two disagreements are expected and registered, not tuned away: $YZ$ type I (about 13 %, 4.5), and $XZ$ type I (0.015 pm/V from the data tensor and 0.012 from the conservative one, against 0.10 ± 0.02) |
| Quantities | An effective coefficient or a phase-matching temperature offered as a tensor entry is refused | Exact refusal |
| Axis models | `axis_models[0] is axis_models[1]` for BBO, also after an override; three distinct objects for LBO | Exact |
| LBO NCPM, implementation | Phase-matching temperatures from the model against an independent evaluation of Eq. 2 of [9] and Eq. 1 of [10], at stated inputs, with $\lambda_3$ computed from $\lambda_1$ and $\lambda_2$ and never taken rounded | Numerical: the root-finding tolerance and rounding |
| LBO NCPM, published column | The model against all 14 calculated temperatures of Kato et al. 2018, Table 1 | No pass or fail. The residuals are reported and registered (section 5), and no cause is inferred from them alone |
| LBO NCPM, independent | The candidates of section 5 that Phase 3 traces to an original measurement outside both fits | The original's stated uncertainty; where none is stated, a tolerance registered before the comparison is run. If no candidate survives, the check is reported as not made |
| LBO frame | The dielectric tensor from the setting's coefficients under $x = a$, $y = c$, $z = -b$ gives the $d_{\text{eff}}$ formulas of 4.5 in the three principal planes, and $d_{24}\sin^2\theta + d_{15}\cos^2\theta$ for type II in $xz$; $\det R = +1$; reversing $b$ changes nothing | Rounding |
| LBO tensor | Alford and Smith's $d_{32}$ and Velsko's $d_{\text{eff}}$ against the default | Against their stated uncertainties; the expected Velsko disagreements (section 5's table, by plate and tensor) registered, not tuned away |
| Identity | The bundle digest changes when any part's digest changes, and is stable across processes (OEP 1) | Exact |

solprop's qualification is affected only in that it gains curated defaults. Its own
checks of phase matching and conversion, against independent references, stay its
own.

### 9. Documentation

- A new manual page, *Second-order crystals*. It covers the convention, the three frames
  with a figure of BBO's setting, the states, the Kleinman model and its departure,
  and how to build a bundle from user-supplied parts.
- `crystals.md` gains the point group and links to the new page.
- *The curated data* (`docs/data.md`) gains the family, its quantities and the
  `[[frames]]` table.
- *Using optmat from a propagation code* gains the bundle.
- A gallery example: BBO's tensor in the dielectric frame, with its states, and the
  Kleinman departure.

### 10. Compatibility and impact

- **No recommended value changes.** BBO's ray models and their digests are unchanged.
  The bundle is new and has its own digest.
- **New public names:** `optmat.solid.crystal`, `optmat.solid.quadratic`,
  `optmat.solid.point_groups`, and four vocabulary quantities. `tests/data/public_api.json`
  is regenerated.
- **`materials.toml` gains `point_group`** for crystals with second-order data. Other
  crystals may gain it as they are reviewed.
- **solprop:** no interface change; its examples take optmat's tensor (Q8, solprop #1049), and
  it gains the integration test of section 6.
- No stored fits change, and no register entries are superseded.

### 11. Alternatives considered

- **Store only the Kleinman tensor.** Rejected: it would discard measured departures
  (Shoji's $d_{15} \ne d_{31}$) and make the propagator's approximation
  indistinguishable from data, which SEP 8 §4.1 forbids.
- **Hold signs as signed values without a sign status.** Rejected: an unmeasured sign
  would look measured.
- **Take tensors from a review or a supplier table.** Rejected by the data rules.
  Reviews, Nikogosyan's included, are leads to primary sources only.
- **Leave the frame to solprop.** Rejected: the frame is a property of the data's
  provenance. Each source's labels must be mapped where the source is read.

### 12. Phases

**Phase 1 — Framework and BBO's frame.**
- **Deliverables:**
  - the vocabulary, `[[frames]]` and the crystal record format;
  - `point_groups`, `quadratic` and `crystal`, under the gate;
  - `point_group` in `materials.toml` for BBO;
  - BBO's setting from Shoji, Bache, Klein and Boyd, and how its senses are fixed, with
    their register decisions (Q1, Q2);
  - `crystal_bundle("BBO")` with its two ray models and every coefficient
    `unavailable` (status `provisional`);
  - `from_parts` for user-supplied tensors;
  - the manual page.
- **Register:** BBO's setting and senses.
- **Verifies:**
  - invariance, forbidden entries and the generators of each listed group's residual
    freedom;
  - units, and d versus χ⁽²⁾;
  - identity, and the refusal of `at_temperature` for BBO's models;
  - the pinned BBO angle.

**Phase 2 — BBO's tensor.**
- **Deliverables:**
  - source records for Shoji 1999, mapping its frame, with $d_{22}$ at four wavelengths
    and the three ratios;
  - Eimerl 1987's d as a check, with the reading of its mirror plane;
  - Klein et al. 2003: its $d_{22}$ and $d_{31}$, its sign evidence, and its
    $d_{\text{eff}}$ values as validators;
  - the `effective_second_order_coefficient` quantity, for Klein's three values;
  - the data and conservative tensors;
  - the reference wavelength of the constant model (Q4) and the Kleinman rule (Q3).
- **Register:** each transcription, the frame maps, the sign status of each
  coefficient, and the reference-wavelength and Kleinman decisions.
- **Verifies:**
  - the $d_{\text{eff}}$ reproduction of each source's expressions;
  - Eimerl's internal bounds;
  - Klein's held-out $d_{\text{eff}}$ values.

**Phase 3 — LBO.**
- **Deliverables:**
  - LBO registered;
  - its three axis models and thermo-optic relation (Kato 1994 with Kato et al. 2018),
    with the thermo-optic model form of section 7 (option A);
  - its frame from Velsko, Chen and Lin (Q5);
  - a curated KDP $d_{36}$ reference, from Shoji et al. 1997 (Q7);
  - Zhang's and Lin's ratios, with Velsko's and Alford and Smith's values as checks;
  - the `phase_matching_temperature` quantity, and the traced list of observations of
    section 5, each marked calibration, reproduction or independent;
  - the data and conservative tensors.
- **Register:** the frame map with its signs, each `chosen` sign, the Kleinman rule, the
  KDP reference, each ratio, the disagreement with Velsko, and the noncritical-matching
  comparison.
- **Register, too:** the residuals against Kato et al. 2018's calculated column.
- **Verifies:** the LBO rows of section 8. Whether an independent temperature check exists
  is a result of this phase, not assumed.

Miller-type dispersion, d(T) and further crystals are later OEPs or recipes.

### 13. Open questions

- **Q1. BBO's setting** (Phase 1). **Decided (2026-12-29, the author):** the mirror is normal to $X$, so
  $d_{22}$ is allowed (Boyd, Table 1.5.2; Shoji; Bache; Klein; Nikogosyan's traditional
  frame; the piezoelectric standards [18, 19], as Banks et al. note, p. 107). The
  sources' $d_{\text{eff}}$ form follows from it (4.5). Eimerl's $d_{11}$, whose p. 7
  places the mirror normal to $y$, is then mapped into it in Phase 2, as Nikogosyan's
  conversion does.
- **Q2. The senses and the signs** (convention in Phase 1, signs in Phase 2).
  - **Decided (2026-12-01, the author):** BBO's senses are fixed by its coefficients,
    $d_{22} > 0$ and $d_{31} > 0$ (4.3), both signs `convention`. The piezoelectric
    standards [18, 19] were the alternative: under them every optical sign of BBO would
    be `unknown` until a source ties a sample's optical signs to its piezoelectric
    senses.
  - No source in hand ties its samples' senses to the crystal, so no relative sign of
    $d_{31}$ and $d_{22}$ is measured (4.5). Klein's result says which of the two
    inequivalent $YZ$ cuts their sample was. Its $|d_{31}|$ is about seven times
    Shoji's, and its $YZ$ value is about 13 % below Shoji's prediction.
  - **Decided (2026-12-01, the author):** the physical signs of $d_{33}$ and $d_{15}$
    relative to $d_{31}$, unmeasured in any source found (4.5), are `chosen`, and the
    tensor is `provisional`. A later measurement replaces the choice. **Decided (2026-12-29, the author):**
    both take $d_{31}$'s sign; for $d_{15}$ it is what Kleinman symmetry gives.
  - Which $|d_{31}|$ is the default, Shoji's or Klein's? A different $d_{31}$ moves the
    type I $d_{\text{eff}}$ by about 6 % at 800 nm SHG: with $d_{22}$ = 2.2 pm/V,
    1.90 against 1.79 pm/V for the cut in which the two terms subtract, and 1.94 against
    2.05 pm/V for the other.
    - **Decided (2026-12-28, the author): Shoji's, 0.04 pm/V.** It comes with the $d_{22}$ of the same
      paper, and its authors kept it in 2009 [33]. Klein's rests on one crystal, in which
      an azimuth error of 1° would produce the whole signal (4.5).
    - The choice is stated, not proven: Chen 1985's ratio lies between the two. The
      spread, 0.04 to 0.26 pm/V, is recorded with the coefficient.
- **Q3. The Kleinman rule** (Phase 2). Options:
  - the permutation mean, $(2d_{15} + d_{31})/3$ in $3m$;
  - the pairwise mean, $(d_{15} + d_{31})/2$;
  - a weighted mean by stated uncertainty, which is undefined for Shoji's ratios, which
    state none;
  - a preferred measured coefficient.

  Which should be the default, and should the bundle offer more than one?

  **Decided (2026-12-28, the author):** the rule is named in each crystal record, and
  the bundle offers one.
  - **BBO: the permutation mean.** It is the fully symmetric part of the tensor, which is
    also what SEP 8 uses when asked to symmetrise, so for BBO both codes give one answer.
    It gives $d_{31} = d_{15} = 0.031$ pm/V from Shoji's printed ratios (0.018 and 0.012)
    times 2.2 pm/V.
  - **LBO: the preferred measured coefficient**, $d_{31}$ and $d_{32}$. Lin's $d_{15}$ and
    $d_{24}$ agree with them within uncertainties of about 20 %. The permutation mean would
    give those less certain values twice the weight and move $d_{31}$ from 0.96 to
    0.92 pm/V and $d_{32}$ from 1.04 to 1.00 pm/V. SEP 8's `symmetrise=True` on the data
    tensor would give those lower values, so solprop is passed the conservative tensor.
- **Q4. The constant model's reference wavelength** (Phase 2). Shoji's $d_{22}$ is 2.6 pm/V at
  0.532 µm and 1.9 pm/V at 1.313 µm. The three ratios are at 1.064 µm only. **Decided (2026-12-29, the author):**
  1.064 µm, stated on the model, until Miller scaling is curated
  (Alford and Smith 2001).
- **Q5. LBO's setting map, values and signs** (Phase 3). **Decided (2026-12-29, the author)**, on the
  evidence of 4.5:
  - the setting is $X, Y, Z = a, b, c$, with $X = a$ fixed by the cell lengths, and the
    dielectric frame $x = +a$, $y = +c$, $z = -b$;
  - $|d_{31}|$, $|d_{32}|$ and $|d_{33}|$ are Zhang's ratios times the curated KDP
    reference as printed (0.39): 0.96, 1.04 and 0.06 pm/V. Lin's
    $d_{15}$ and $d_{24}$ enter the data tensor;
  - $+Z$ is fixed by $d_{32} > 0$ (`convention`), as for BBO. Then $d_{31} < 0$ is
    `measured` (Lin alone), $d_{15} < 0$ is `measured` (Velsko) and $d_{24}$ takes
    $d_{32}$'s (`chosen`, by Kleinman symmetry);
  - $d_{33}$'s sign is `chosen`. **Decided (2026-12-28, the author):** Lin's, opposite to
    $d_{31}$. It is the only direct measurement. Recent calculations dispute it, and Velsko's off-plane data
    fit the Fuzhou set poorly. LBO's tensor is therefore `provisional`, for the `chosen`
    signs of $d_{33}$ and $d_{24}$ and for the KDP reference, which states no uncertainty
    where it was read.

  **Decided (2026-12-28, the author):** 1.04 pm/V for $d_{32}$, over Velsko's 0.83 pm/V
  (SHG) and 0.85 pm/V (THG). For 1.04: Lin, Chen 1989 and Zhang, which share an author, and
  one independent absolute measurement (Alford and Smith). For Velsko's: one careful
  experiment whose BBO control is right (4.5). The choice changes the type I
  $d_{\text{eff}}$ by 25 % and the low-depletion conversion efficiency by a factor of about
  1.6.
- **Q6. Index order for a biaxial crystal** (Phase 3). **Deferred to Phase 3.** $n_x < n_y < n_z$ holds for LBO at
  all 16 wavelengths of Chen 1989 (0.254–1.064 µm, room temperature). It is still to be
  checked over the curated model's whole wavelength and temperature range. If it fails
  somewhere, the labelling is fixed at one stated point and kept elsewhere.
- **Q7. KDP's $d_{36}$** (Phase 3). **Decided (2026-12-29, the author):** Shoji et al. 1997 [26],
  0.39 pm/V at 1.064 µm, on an absolute scale independent of the values assumed by Velsko
  and Eimerl. Eckardt's 0.38 pm/V, the quartz ratio of [27] and Eimerl's mean are checks
  (4.6). Its uncertainty is to be read from the library's copy when curated.
- **Q8. The handoff to solprop** (before acceptance). SEP 8 is final and settles this.
  **Decided (2026-12-29, the author):** solprop takes the bundle through its existing `CrystalMedium`,
  with each distinct axis model wrapped once and the bundle digest in `source` (section 6).
  A constructor that takes a `CrystalBundle` and
  records its digest is a convenience solprop can add later.
- **Q9. Uncurated citations and statements from memory** (before acceptance). Resolved
  on 2026-12-01 (OEP 0 §7):
  - the DOIs of refs. 4, 5 and 17 resolved;
  - refs. 4, 5, 16 and 17 checked against the library's copies, with Nikogosyan's frame
    re-read on the page;
  - the statement that KGW is monoclinic removed, no source being in hand;
  - the piezoelectric standards [18, 19] read: they fix the $3m$ setting and its senses
    (4.3).

### 14. References

1. Eimerl et al., *Journal of Applied Physics* **62**, 1968 (1987).
   doi:10.1063/1.339536
2. Shoji et al., *J. Opt. Soc. Am. B* **16**, 620 (1999).
   doi:10.1364/josab.16.000620
3. Bache et al., *Opt. Mater. Express* **3**, 357 (2013). <!-- codespell:ignore mater -->
   doi:10.1364/ome.3.000357
4. R. S. Klein, G. E. Kugel, A. Maillard, A. Sifi and K. Polgar, *Opt. Mater.* **22**, <!-- codespell:ignore mater -->
   163 (2003). doi:10.1016/S0925-3467(02)00360-9. Not yet curated.
5. D. N. Nikogosyan, *Appl. Phys. A* **52**, 359 (1991). doi:10.1007/BF00323647. A
   review; not yet curated.
6. Velsko et al., *IEEE J. Quantum Electron.* **27**, 2182 (1991).
   doi:10.1109/3.135177
7. Chen et al., *J. Opt. Soc. Am. B* **6**, 616 (1989). doi:10.1364/JOSAB.6.000616.
   Not yet curated.
8. Lin et al., *J. Appl. Phys.* **67**, 634 (1990). doi:10.1063/1.345765. Not yet
   curated.
9. K. Kato, *IEEE J. Quantum Electron.* **30**, 2950 (1994). doi:10.1109/3.362711. Not
   yet curated.
10. K. Kato, S. G. Grechin and N. Umemura, *Laser Phys.* **28**, 095403 (2018).
    doi:10.1088/1555-6611/aac9df. Not yet curated.
11. W. J. Alford and A. V. Smith, *J. Opt. Soc. Am. B* **18**, 524 (2001).
    doi:10.1364/JOSAB.18.000524. Not yet curated.
12. Tamošauskas et al., *Opt. Mater. Express* **8**, 1410 (2018). <!-- codespell:ignore mater -->
    doi:10.1364/ome.8.001410. Curated (`tamosauskas_2018`).
13. Riedel et al., *Opt. Express* **22**, 17607 (2014). doi:10.1364/oe.22.017607
14. Boyd, *Nonlinear Optics*, Elsevier (2020). doi:10.1016/c2015-0-05510-1
15. Armstrong et al., *Phys. Rev.* **127**, 1918 (1962).
    doi:10.1103/physrev.127.1918
16. K. Kato, N. Umemura and T. Mikami, Proc. SPIE **7582**, 75821L (2010).
    doi:10.1117/12.841913 (as printed on its first page). Not yet curated.
17. P. S. Banks, M. D. Feit and M. D. Perry, *J. Opt. Soc. Am. B* **19**, 102 (2002).
    doi:10.1364/JOSAB.19.000102. Not yet curated.
18. "Standards on Piezoelectric Crystals, 1949", *Proc. IRE* **37**, 1378 (1949).
    doi:10.1109/JRPROC.1949.229975. Read from the PDF; not in the library.
19. "IEEE Standard on Piezoelectricity", ANSI/IEEE Std 176-1987 (IEEE, 1988),
    withdrawn. doi:10.1109/IEEESTD.1988.79638. Read from the PDF; not in the library.
20. C. Chen, B. Wu, A. Jiang and G. You, *Sci. Sin. Ser. B* **28**, 235 (1985). No DOI.
    Read from the scan; in the library, not yet curated.
21. D. A. Roberts, *IEEE J. Quantum Electron.* **28**, 2057 (1992).
    doi:10.1109/3.159516. In the library, not yet curated.
22. R. C. Eckardt, H. Masuda, Y. X. Fan and R. L. Byer, *IEEE J. Quantum Electron.*
    **26**, 922 (1990). doi:10.1109/3.55534. In the library, not yet curated.
23. H. Nakatani, W. R. Bosenberg, L. K. Cheng and C. L. Tang, *Appl. Phys. Lett.*
    **52**, 1288 (1988). doi:10.1063/1.99680. In the library, not yet curated.
24. P. Ney, A. Maillard, M. D. Fontana and K. Polgár, *J. Opt. Soc. Am. B* **17**, 1158
    (2000). doi:10.1364/JOSAB.17.001158. In the library, not yet curated.
25. Zhang et al., *J. Opt. Soc. Am. B* **24**, 2877 (2007). doi:10.1364/josab.24.002877
26. Shoji et al., *J. Opt. Soc. Am. B* **14**, 2268 (1997). doi:10.1364/josab.14.002268
27. Jerphagnon and Kurtz, *Phys. Rev. B* **1**, 1739 (1970).
    doi:10.1103/physrevb.1.1739
28. Miller and Nordland, *Phys. Rev. B* **2**, 4896 (1970). doi:10.1103/physrevb.2.4896
29. Etxebarria et al., *J. Appl. Crystallogr.* (2007). doi:10.1107/s0021889807033663
30. Nikogosyan, *Appl. Phys. A* **58**, 181 (1994). doi:10.1007/bf00324374. A review.
31. Gontijo et al., *Opt. Commun.* (1994). doi:10.1016/0030-4018(94)90670-x
32. Chen et al., chapter 3 of *Nonlinear Optical Borate Crystals*, Wiley-VCH (2012).
    doi:10.1002/9783527646388.ch3. A review.
33. Shoji and Kondo, *The Review of Laser Engineering* **37**, 235 (2009), in Japanese.
    doi:10.2184/lsj.37.235
34. Dmitriev and Nikogosyan, *Opt. Commun.* **95**, 173 (1993).
    doi:10.1016/0030-4018(93)90066-e
35. Eimerl, *Ferroelectrics* **72**, 95 (1987). doi:10.1080/00150198708017942. A review.
36. Li et al., *J. Cryst. Growth* (2024). doi:10.1016/j.jcrysgro.2023.127492

Refs. 25–35 were read from PDFs and ref. 36 on the publisher's page (2026-12-28), some in
part. None is curated yet.

## Part II — Implementation record

### Phase 1 — Framework and BBO's frame

- **Scope:** Phase 1 of section 12, 2026-12-29, implemented by Opus 5.6 (AI) for Chris
  Brahms, on `feature/oep-0009-framework`.
- **Delivered:**
  - The vocabulary: the family `second_order` with `second_order_coefficient`,
    `second_order_coefficient_ratio`, `effective_second_order_coefficient` and
    `phase_matching_temperature`, their processes, conventions and sign statuses
    (`src/optmat/vocabulary.py`); `[[frames]]` in source records, as `Source.frames`
    (`src/optmat/datasets.py`); the point group of a material, given for BBO
    (`src/optmat/materials.py`, `data/materials.toml`).
  - `src/optmat/solid/point_groups.py` (new): the 20 noncentrosymmetric groups that allow
    a quadratic tensor, their invariant projector and their residual freedom.
  - `src/optmat/solid/quadratic.py` (new): `Coefficient`, `QuadraticTensor`, its states,
    and the Kleinman rule `permutation_mean`.
  - `src/optmat/solid/crystal.py` (new): `Sense`, `CrystalFrame`, `CrystalBundle` (with
    `from_parts`), `load_crystal` and `crystal_bundle`. The reader of a record's
    coefficients is `solid/_crystal_records.py`.
  - `data/solid/crystals/BBO.toml`: BBO's setting, senses and axis models; its four
    coefficients `unavailable`.
  - Tests: `tests/test_axes.py`, `tests/test_second_order_records.py`,
    `tests/solid/test_point_groups.py`, `test_quadratic.py`, `test_crystal.py` and
    `test_bbo_crystal.py`.
  - The manual page {doc}`../second_order` with a figure of BBO's setting
    (`docs/gallery/solids/plot_bbo_axes.py`); sections on {doc}`../data` and
    {doc}`../propagation`; three modules added to the declared public surface.
- **Deviations from the proposal:**
  - The parameters are named `temperature_k` and `wavelengths_nm`, as in existing
    records; section 5 writes `temperature` and `wavelengths`.
  - `phase_matching_temperature` enters the vocabulary now, although its first data come
    in Phase 3.
  - Only the rule `permutation_mean` is built. LBO's rule comes with LBO.
  - For the groups `4` and `6` only the 180° rotation about $X$ is a freedom. Section 4.3
    also lists any rotation about $Z$, which changes none of their coefficients.
  - A crystal record gives each value a `sense`, `+` or `-`, beside its sign status: a
    source of unknown sign gives only a magnitude.
  - Coefficients joined by the Kleinman rule take the least trusted sign status among
    them, and one uncertainty: the weighted linear sum of theirs (they share a scale), in
    quadrature with the largest departure in the joined set. Section 4.4 leaves this open.
    A neglected coefficient enters only through that departure.
  - A coefficient that fixes a sense must be named by the tensor, and cannot be
    neglected; it may be unavailable. No other coefficient's sign may be called a
    convention, except, in a tensor that a Kleinman rule derived, that of one joined to it.
  - Axes of different names must have separate model objects. The digest does not record
    which axes share an object, and a code may tell the optic class by it.
  - `from_parts` takes a `temperature`, which section 6 does not list. Its bundle is named
    `user/<material>`.
- **Decisions:** Q1, the mirror normal to $X$ (TC-1200); Q2, the senses by $d_{22} > 0$ and
  $d_{31} > 0$ (TC-1201). Made in this phase: an axis model that names no axis is accepted
  on any axis, so that a user's own Sellmeier formula can be used, and an unlabelled model
  on the wrong axis is therefore not caught; a model with a temperature of its own must
  match the bundle's; `with_parameters` on a derived tensor clears its rule; a curated ratio
  must refer to a coefficient of the same crystal, until Phase 3 needs KDP.
- **Register entries:** TC-1200 to TC-1202.
- **Verification:** what section 7 asks of Phase 1. The projector reproduces the
  forbidden patterns and the counts of independent components of every group; named
  coefficients determine the tensor, or it is refused; the states stay distinct, and `d`
  raises on an unavailable coefficient; the Kleinman tensor is symmetric in all three
  indices, and its departure is reported; an `mm2` tensor turned to a polar axis along $y$
  is invariant under the turned group and has the entries and signs of section 4.5; each part
  changes the bundle's digest, which is the same in a fresh interpreter; each rotation of
  section 4.3 reverses exactly the coefficients it names. BBO's type I angle for 800 nm,
  computed from the bundle, is the pinned 29.226° (a regression check, not an independent
  one).
- **Checked against the primary:** the pages cited in TC-1200 and TC-1201, read in the
  library, except the two piezoelectric standards, which were read for this proposal and
  not again.
- **Review:** a fresh-context AI review (Opus 5.6) of the branch re-derived every group's
  pattern and both frame maps with its own code and confirmed them. Its findings on the
  record reader, the check of the senses, the messages of `crystal_bundle` and the
  uncertainty of a joined coefficient were reproduced by failing tests and fixed. A second
  AI review (GPT-6), of the pull request, found that an unmeasured sign could be called a
  convention and so give a `validated` tensor, and that one digest could stand for a
  uniaxial and a biaxial crystal; both were reproduced by failing tests and fixed.
- **Limitations:** BBO has no tensor, so its bundle is `provisional` and its numbers
  raise. Its linear models hold at one assumed temperature, 293.15 K. The handoff to
  solprop is documented and not run here.
- **Open questions:** none beyond section 13.
- **Handoff:** Phase 2 curates Shoji et al.'s, Klein et al.'s and Eimerl et al.'s values
  with their `[[frames]]`, fills `[coefficients]` in `BBO.toml` and closes TC-1202.

### Phase 2 — BBO's tensor

- **Scope:** Phase 2 of section 12, 2026-12-29, implemented by Opus 5.6 (AI) for Chris
  Brahms, on `feature/oep-0009-bbo`.
- **Delivered:**
  - Source records `shoji_1999` ($d_{22}$ at four wavelengths, three ratios),
    `klein_2003` (three effective coefficients; $d_{22}$ and $d_{31}$ as checks) and
    `eimerl_1987` ($d_{11}$ and two bounds, as checks), each with its frame;
    `tools/extract/shoji_1999.py`.
  - BBO's tensor in `data/solid/crystals/BBO.toml`, at 1.064 µm: $d_{22}$ = 2.2, $d_{31}$ =
    0.0396, $d_{33}$ = 0.0418 and $d_{15}$ = 0.0264 pm/V; in the conservative tensor
    $d_{31} = d_{15}$ = 0.0308 pm/V.
  - `bound` for a second-order value that is a limit; a crystal record refuses it.
  - The manual's values and open points ({doc}`../second_order`) with a figure
    (`docs/gallery/solids/plot_bbo_tensor.py`).
  - Tests: `tests/solid/test_bbo_sources.py`, and BBO's record in `test_bbo_crystal.py`.
- **Deviations from the proposal:**
  - Section 12 asks for the $d_{\text{eff}}$ expressions of each source to be reproduced.
    Eimerl et al.'s Eq. 17 is, but for the sign of $d_{11}$: the tensor in the axes they
    declare gives the opposite one (TC-1250).
  - Klein et al.'s conclusion that $d_{31}$ and $d_{22}$ have opposite signs is not stored as
    a measured sign. The datasets say `unknown`, and the record's notes give the statement
    and why (section 4.5; TC-1248).
  - Eimerl et al.'s $d_{22}$ is forbidden in $3m$ in their axes. They bound it for the
    alternative space group R3, and it is curated as that bound.
- **Fixed from Phase 1:** a crystal given an integer temperature had another digest than
  with the same number as a float. A coefficient whose conventional sign the Kleinman rule
  reverses now takes the measured sign that outweighed it.
- **Decisions:** those of Q2 ($|d_{31}|$, TC-1252; the chosen signs, TC-1255 and TC-1256), Q3
  (TC-1253) and Q4 (TC-1254).
- **Register entries:** TC-1247 to TC-1257; TC-1202 is resolved.
- **Verification:** Shoji et al.'s eight effective coefficients follow from their $d_{22}$
  within rounding; Klein et al.'s and Shoji et al.'s forms of $d_{\text{eff}}$ are the
  tensor's in this setting; Klein et al.'s $d_{22}$ and $d_{31}$ follow from their effective
  coefficients; Eimerl et al.'s bound holds for Shoji et al.'s $d_{31}$ and not for Klein et
  al.'s. Held out, at the phase-matching angle without walk-off, as Klein et al. and section
  4.5 have it: their type II value agrees (1.56 against 1.50 ± 0.07 pm/V); the two type I
  values lie outside their uncertainties (2.01–2.04 against 1.76 ± 0.08, and 0.012–0.015
  against 0.10 ± 0.02 pm/V). TC-1257 gives the values with walk-off, and the difference
  against both papers' uncertainties. Section 4.5's $eee$ values, 0.047 and −0.007 pm/V, are reproduced. The
  handoff of section 6, run by hand against solprop's `main` (be7d997b6), gives a uniaxial
  medium that passes `symmetry_tolerance=1e-12`, with a `source` that ends with the
  bundle's digest, also after `with_parameters`.
- **Checked against the primary:** every transcribed number, on its page in the library;
  the $d_{22}$ row of Shoji et al.'s Table 2 also against the table's image. The calculations
  cited for the sign of $d_{33}$ and Chen et al. 1985 were not read again.
- **Review:** a fresh-context AI review (Opus 5.6) read the three papers in the library,
  checked every transcribed number and re-derived the maps, the effective coefficients and
  the Kleinman mean with its own code. It found no wrong value. It corrected the azimuth in
  the note on Klein et al.'s $YZ$ form, and asked for the walk-off in the comparison.
- **Limitations:** the tensor is `provisional` and holds at 1.064 µm. Three of its four
  coefficients have no stated uncertainty.
- **Open questions:** the two differences from Klein et al.'s type I values (TC-1257).
- **Handoff:** Phase 3 adds LBO, with KDP's $d_{36}$ as a reference.

### Phase 3 — LBO

- **Scope:** Phase 3 of section 12, 2026-12-29, implemented by Opus 5.6 (AI) for Chris
  Brahms, on `feature/oep-0009-lbo`.
- **Delivered:**
  - LBO as a biaxial material, and KDP's point group. The forms `n2_sellmeier_poles` and
    `thermo_optic` (`src/optmat/solid/models/thermo_optic.py`): a Sellmeier formula of one
    source moved by the temperature relation of another. A formula may declare itself
    `provisional`.
  - Kato's 1994 indices with his temperature relation (`kato_1994/index_*`, the default), and
    with Kato et al.'s of 2018 (`kato_2018/index_*`).
  - The Kleinman rule `preferred`. A crystal record may scale a ratio by a value of another
    crystal, take that value at another wavelength with a register entry, and name the
    dataset that measured a sign.
  - LBO's record (`data/solid/crystals/LBO.toml`), at 1.064 µm: $d_{31}$ = −0.962, $d_{32}$ = 1.042,
    $d_{33}$ = 0.0608, $d_{15}$ = −0.897 and $d_{24}$ = 0.983 pm/V; in the conservative tensor
    $d_{15} = d_{31}$ and $d_{24} = d_{32}$.
  - Source records for the coefficients (`zhang_2007`, `lin_1990`, `velsko_1991`,
    `alford_2001`), for KDP's reference (`shoji_1997`, `eckardt_1990`, `jerphagnon_1970`,
    `eimerl_1987b`) and for phase-matching temperatures (`ukachi_1992`, `gontijo_1994`,
    `xuan_2015`, `liu_2020`, `hong_2009`, `wu_1993`, and Table II of `kato_1994`).
  - The manual's sections ({doc}`../second_order`, {doc}`../crystals`) and a figure
    (`docs/gallery/solids/plot_lbo_phase_matching.py`).
- **Deviations from the proposal:**
  - **The default temperature relation is Eq. 4 of [9], not Eq. 1 of [10]** (section 4.5), decided
    by Chris Brahms because LBO is mostly used to double light near 1.030 µm (TC-1259). There
    Eq. 4 gives 194.2 °C and the other 202.3 °C. Kato's own measurements give 194.4 °C, and
    others report 188 to 190 °C.
  - **The independent check is Ukachi et al.'s** (1992), which section 5 does not list as a
    candidate. It is independent of the 2018 relation only: [9] shows those points beside its
    fit.
  - The tolerance is wider than the stated ±0.5 °C. It adds the effect of the position in the
    oven, which they neglect, and the rounding of the wavelength; it was committed before the
    comparison (TC-1271).
  - Two of their wavelengths are corrected, 1.110 to 1.100 µm and 1.25 to 1.253 µm, from their
    own figures and first paper (TC-1272).
  - $d_{15}$ and $d_{24}$, measured at 1.079 µm, are scaled by KDP's $d_{36}$ at 1.064 µm (TC-1267).
  - KDP's $d_{36}$ carries ±5 %, which Shoji et al. (1997, p. 2272) state for their absolute
    scale (TC-1261).
  - Section 5's table prints 0.85 and 0.66 pm/V in the data column for the two type II plates.
    From Lin et al.'s ratio unrounded they are 0.843 and 0.654.
- **Decisions:** Q6, the index order: $n_x < n_y < n_z$ holds from 0.266 to 1.908 µm at 20, 110,
  200 and 320 °C, so the axes keep their names (TC-1264). The sense of $+c$ (TC-1265), the
  chosen signs of $d_{33}$ and $d_{24}$ (TC-1268, TC-1269) and the rule (TC-1270) are those of Q5
  and Q3. Kato's equations are used as printed, with the vacuum wavelength and as the absolute
  index, since he states no medium (TC-1258).
- **Register entries:** TC-1258 to TC-1276.
- **Verification:**
  - **Implementation.** The 29 phase-matching temperatures of two separate evaluations, 14 for the
    2018 relation and 15 for Eq. 4, are reproduced within 1e-5 °C.
  - **The published calculated column** of [10] is not reproduced for sum-frequency generation, as
    section 5 found (TC-1274).
  - **Ukachi et al.** Neither relation passes at all four wavelengths. Model minus observed at
    1.025, 1.100, 1.150 and 1.200 µm: +10.9, −0.6, −0.4 and +2.4 °C for Eq. 4, and +20.8, −4.4,
    −4.2 and +1.5 °C for the 2018 relation, against about ±1.7 °C (TC-1273).
  - **The candidates of section 5** (TC-1275). Six originals were sought and obtained. None
    became an independent confirmation. The 195.5 °C at 1.029 µm that a review quotes from Hong
    et al. (2009) is their calculation with Eq. 4; they measured about 189.1 °C at the crystal's
    mount.
  - **The tensor** (TC-1276). It agrees with Alford and Smith's $d_{32}$, and is 19 to 25 % above
    Velsko et al.'s four plates in the data column, as section 5 expected: about 2 combined
    uncertainties for type I, and less than 1 for type II. The Kleinman-symmetric tensor is 33 and
    27 % above the type II plates, 2.4 and 2.2 combined uncertainties.
  - **The handoff** of section 6, run by hand against solprop's `main` (be7d997b6), gives a biaxial
    medium that passes `symmetry_tolerance=1e-12`, with the bundle's digest in its `source`, at
    20 °C and at 149 °C, and with the heated index.
- **Checked against the primary:** every transcribed number, on its page in the library, and the
  tables of Shoji et al. 1997, Ukachi et al. and Kato et al. 2018 also against their images. The
  papers of TC-1275 were added to the library afterwards. Hong et al. (2009) and Wu et al. (1993)
  are curated, the second against its table's image; Lin et al. (1991, 1993) print their
  temperatures in figures only and are not.
- **Review:** one independent review of the branch by a second AI reader (Opus 5.6), which compared
  the source records with their pages and recomputed the tensor and the temperatures. It found no
  wrong value. It found that the text left out Kato's own measurements near 1.030 µm, that
  a rule with an empty name was accepted, and three statements stronger than their evidence. All
  were corrected.
- **Limitations:** LBO is `provisional`. Its phase-matching temperature near 1.030 µm is uncertain
  by several °C: Kato measured 194.4 °C (Eq. 1a of [9], to 2 °C), the points on which the default
  was built, and others report 188 to 190 °C. Its tensor is the one at 1.064 µm at every temperature.
- **Open questions:** whether Kato's measurements or the lower reported temperatures are wrong
  near 1.030 µm; the scale of Velsko et al.'s plates.
- **Handoff:** a measurement of the noncritical temperature near 1.030 µm, with a calibrated
  thermometer in contact with the crystal, would settle the first.

## Part III — History

- 2026-12-01: Drafted. Tracking issue [#51](https://github.com/LupoLab/optmat/issues/51).
- 2026-12-01: Klein et al. 2003, Nikogosyan 1991, Banks et al. 2002 and Kato et al. 2010
  read from their PDFs; BBO sign evidence and Q1–Q2 revised.
- 2026-12-01: Reviewed by Opus 5.5 (AI). Revised accordingly:
  - the setting now fixes the senses of polar axes, and the relative sign of $d_{31}$
    and $d_{22}$ in $3m$ is shown to depend on both senses, so Klein's evidence no
    longer establishes it;
  - second-order process and convention sets, kept apart from the third-order ones;
  - temperature and joint validity in the interface;
  - sign statuses, including `chosen`, and the status rule;
  - the $d_{\text{eff}}$ form derived, no longer resting on the unmerged prototype;
  - every open question assigned to a phase or to acceptance;
  - Klein's $d_{\text{eff}}$ values made held-out validators;
  - the Kleinman rules defined precisely;
  - Boyd's general tables cited;
  - the complete list of settings;
  - `measured` renamed `data`.
- 2026-12-01: Reviewed by Fable 5.2 (AI). Revised accordingly:
  - the residual freedom of a point group is defined generally, including $\bar 42m$'s
    90° rotation and the single-axis groups;
  - senses may be fixed by coefficient signs, and the recommendation for BBO is
    $d_{22} > 0$, $d_{31} > 0$, which moves the open sign question to $d_{33}$ and $d_{15}$;
  - a thermo-optic model form is proposed for Phase 3, and BBO's temperature
    dependence is put outside the phases;
  - values scaled by an assumed reference are stored as printed, with the assumed
    value;
  - the status rule now makes a tensor without stated uncertainties, or a bundle
    without a tensor, `provisional`;
  - Klein's validators are complete, and their dependence is stated;
  - Phase 2 no longer depends on Phase 3's KDP reference;
  - uncurated library references are marked;
  - minor wording and interface fixes.
- 2026-12-01: The DOIs of refs. 4, 5, 7–11 and 17 checked against Crossref. Refs. 4, 5,
  16 and 17 re-read in the library. Banks et al.'s second-order tables corrected to
  Tables 2–5; the IRE/IEEE standards they cite added for the $3m$ setting; their
  unconstraining $d_{33}$ fit and the unpublished sign report noted; Nikogosyan's frame
  confirmed on the page; the KGW statement removed.
- 2026-12-01: The piezoelectric standards [18, 19] read from their PDFs. They fix the
  $3m$ setting and its senses by positive piezoelectric $d_{33}$ and $d_{22}$; 4.3, Q1,
  Q2 and Q9 updated, and Q9 resolved.
- 2026-12-01: Q2 decided by the author: senses by coefficient signs. A literature search
  for the sign of $d_{33}$ and $d_{15}$ relative to $d_{31}$ found no measurement and a
  split among calculations (4.5, refs. 20–24); the author decided on `chosen` signs,
  with the same sign as $d_{31}$ proposed.
- 2026-12-28: Revised by Opus 5.6 (AI) after a literature search for the magnitudes of both
  tensors (refs. 25–36). LBO's frame corrected: $a$ is the dielectric $x$, and the
  right-handed map needs $z = -b$. The exchange of $d_{31}$ and $d_{32}$ in later reviews
  noted. Proposals added for the default values, the Kleinman rules, LBO's signs and the
  KDP reference (Q2, Q3, Q5, Q7), and the handoff matched to SEP 8's final interface (Q8).
  The two AI reviews above predate this revision.
- 2026-12-28: A fresh-context AI review (Opus, read only) of this revision checked it
  against the sources and by calculation. Its findings were checked and applied: Velsko's
  THG values and BBO control, Roberts's set and Chen's phase-matched value added; Velsko's
  sign evidence assigned to $d_{32}$ and $d_{15}$; Chen 1985's uncertainty corrected; the
  expected disagreements given per process.
- 2026-12-28: The author decided, as proposed: Shoji's $|d_{31}|$ for BBO (Q2); the
  Kleinman rules (Q3); $d_{32}$ = 1.04 pm/V and Lin's sign of $d_{33}$ for LBO (Q5).
- 2026-12-28: Reviewed by GPT-6 (AI). Revised accordingly: the solprop handoff adapts each
  distinct axis model once and carries the bundle digest (section 6, Q8); LBO's
  phase-matching temperatures separated into calibration, reproduction and candidate
  independent checks; two quantities added for effective coefficients and phase-matching
  temperatures; the $eee$ example and the expected BBO and LBO disagreements computed from
  named tensors.
- 2026-12-28: Scoped re-review by GPT-6 (AI). Revised accordingly: LBO's temperature check
  split into an implementation test and reported residuals against the published column,
  which its own formulas do not fully reproduce; the handoff example caches by object.
- 2026-12-29: Reviewed by Chris Brahms (human) and accepted in
  [#96](https://github.com/LupoLab/optmat/pull/96). The proposals of Q1, Q2, Q4, Q5, Q7
  and Q8 recorded as decided; Q6 deferred to Phase 3. No value or interface changed.
- 2026-12-29: Phase 1 implemented (Part II); status `In progress`.
- 2026-12-29: Phase 2 implemented (Part II).
- 2026-12-29: Phase 3 implemented (Part II). The default temperature relation of LBO changed
  from Kato et al. 2018 to Kato 1994, decided by Chris Brahms.
