# MINERvA master-tuple weights

`extract_event_rates.py` writes the raw and tuned central-value (CV) truth
event rates on the two 3D grids. `valencia_bdt.py` exports inputs and factors
for the Valencia-exclusive 2p2h BDT. Its CSV can be joined to the same sample
by zero-based `truth_entry`. Keep each input file's CSV separate.

## Repository and local workspace

`minerva_tune/` is the Git repository. It contains the Python extractors,
tune implementation, C++ adapters, plotters, run scripts, and documentation.
The ignored `workdir/` directory holds local playlists, notebooks, reference
papers, debug analyses, and all generated rates, cross sections, and PDFs.
The Quinn comparison and its local source copies live under `workdir/`.

```text
minerva_tune/
├── extraction/
│   ├── config.json
│   ├── include/       # C++ MAT bridges
│   └── src/           # Python extractors, weights, conversion and plots
├── batch/             # Grid preparation, worker, retrieval and pooling
├── runone.sh          # Local execution
├── setup.sh
└── workdir/           # Ignored inputs, results, debug and grid runs
```

The grid workflow in `batch/` is a development draft. Grid submission
validation is deferred until a ROOT-compatible GENIEstudy environment
archive is available.

After activating the GENIEstudy environment and sourcing the 2026 MAT setup,
run `bash runone.sh --compare-long` from the repository root. The script
reads `workdir/longMC.txt` and writes its results in `workdir/`. From inside
`workdir/`, the equivalent command is `bash ../runone.sh --compare-long`.
The other run modes use the same workspace. For a fresh checkout, create
`workdir/` and supply the appropriate local playlist files before running.
Manual Python commands in this README assume the repository root as the
current directory and use explicit workspace paths for outputs.

## What the reweights do

### One simulated event, one product

GENIE v2 supplies the interaction, the final-state particles, and their
kinematics. We apply the truth signal cuts to that record. A selected event
contributes one count to its raw bin and the following dimensionless weight
to its tuned bin:

$$
w_i=w_{\rm flux}\,w_{\rm 2p2h}\,w_{\rm RPA}\,
    w_{\rm GENIE}\,w_{\rm axial}\,w_{\rm FSI}\,w_{\rm MINOS}.
$$

A factor of 1 leaves the contribution alone, 0.7 reduces it by 30%, and 0
removes it from the weighted rate. The weights act on the same event record.
For example, elastic FSI can change how much a proton event contributes to a
bin while its stored proton momentum and bin assignment stay fixed.

The transfer variables are $q_0=E_\nu-E_\ell$, $Q^2=-q^\mu q_\mu$,
and $q_3=|\vec q|=\sqrt{Q^2+q_0^2}$, using $c=1$. The code gets
$Q^2$ from the generator branch *mc_Q2* and converts the tuple's MeV and
MeV² to GeV and GeV² for the calibrations. The plotted $q_0^{QE}$ is
the separate muon-based QE estimator. The weights use true transfer.

### Flux and MINOS efficiency

MAT looks up the generated flux and the corrected central-value flux in
the playlist calibration. With the flux constraint enabled in our adapter,
the weight is

$$
w_{\rm flux}(E_\nu)=
\frac{\phi_{\rm corrected}(E_\nu)}{\phi_{\rm generated}(E_\nu)}.
$$

MAT uses the event's neutrino PDG for the medium-energy playlist and the
muon-neutrino lookup for low-energy playlists. It interpolates the two
histograms through 75 GeV and uses bin contents above 75 GeV. If either
lookup is zero, it returns 1. This factor changes the simulated beam
spectrum entering the prediction.

The MINOS factor corrects reconstructed muon matching efficiency. For
medium-energy FHC or RHC it uses the MAT correction as a function of the
muon momentum at MINOS, batch protons on target, and horn polarity.
In the current truth-only extraction $w_{\rm MINOS}=1$ for every event.

### Valencia low-recoil 2p2h

In a 2p2h interaction, the nuclear response can eject two nucleons and leave
two holes in the nucleus. The low-recoil fit changes the strength and shape
of the existing Valencia contribution in $(q_0,q_3)$. For GENIE
interaction type 8 on targets with atomic number $Z_{\rm target}\ge2$,
the central-value weight is one plus a correlated Gaussian:

$$
\begin{aligned}
x&=(q_0-\mu_0)/s_0, \qquad y=(q_3-\mu_3)/s_3,\\
w_{\rm 2p2h}&=1+A\exp\left[-\frac{x^2+y^2-2\rho xy}{2(1-\rho^2)}\right].
\end{aligned}
$$

The 2026 calibration *fit-mec-2d-noScaleDown-penalty00300-best-fit.txt*
gives $A=10.5798$, $(\mu_0,\mu_3)=(0.254032,0.50834)$ GeV,
$(s_0,s_3)=(0.0571035,0.129051)$ GeV, and $\rho=0.875287$.
At the center the factor is 11.5798. Far from the enhanced region it
approaches 1. For other interaction types and hydrogen the factor is 1.
The Valencia-exclusive BDT scores are a separate study and are excluded
from this product.

### Valencia RPA on nuclear QE

RPA (random-phase approximation) accounts for collective nuclear
correlations in the QE response. The calibration represents a ratio of
the Valencia response with RPA to the response without RPA. The result
can suppress or enhance the predicted rate depending on the transfer.

For GENIE type 1 with $Z_{\rm target}\ge6$, MAT looks up the relativistic
central-value ratio in the material- and beam-mode-dependent table.
The two-dimensional branch uses approximately MeV-sized bins in
$(q_3,q_0)$ and subtracts a calibrated offset from the $q_0$ bin to align
the GENIE and Valencia energy-transfer conventions. The implementation
caps the lookup bin at 2999 for transfers of 3 GeV or more, looks up
$q_0$ bin 18 below 18 MeV, and retries 150 bins higher in $q_3$ when
$q_0<150$ MeV and the initial ratio after its zero-bin safeguard is above
0.9. For $3<Q^2<9\ \mathrm{GeV}^2$ the installed code instead uses the
one-dimensional relativistic $Q^2$ histogram. At $Q^2\ge9\
\mathrm{GeV}^2$, or if the final ratio falls outside $[0.001,2]$, it
returns 1. QE on lighter targets and all other interaction types get 1.

### GENIE pion corrections

The v4 GENIE configuration turns on two factors. They multiply:

$$
w_{\rm GENIE}=w_{\rm nonres\,\pi}\,w_{\rm RES}.
$$

- **Nonresonant single-pion reduction.** The factor is 0.43 if element 2
  (zero-based) of either *truth_genie_wgt_Rvn1pi* or
  *truth_genie_wgt_Rvp1pi* is below 1. Otherwise it is 1. MAT uses those
  variation weights as tags for the generator's nonresonant component.
- **Deuterium bubble-chamber fit.** On charged-current resonance events
  (interaction type 2 and current 1), let $w_-$ be element 2 of
  *truth_genie_wgt_MaRES*. MAT shifts the resonant axial mass from 1.12 to
  0.94 GeV using the stored down variation for a 0.22 GeV step and raises
  the resonance normalization from 1 to 1.15:

  $$
  w_{\rm RES}=1.15\left[1+\frac{|0.94-1.12|}{0.22}(w_--1)\right].
  $$

  For example, $w_-=0.90$ gives $w_{\rm RES}\simeq1.0559$. The shift
  and normalization can partly offset one another. The factor is 1
  outside charged-current resonance. The correlated resonance-fit
  systematic variations are outside this central-value calculation.

### QE axial form factor (Y=4)

The axial form factor enters the weak nucleon current. It affects the
QE cross section through axial terms and interference with the vector
current. A dipole uses a single shape parameter $M_A$. The z-expansion
uses a polynomial in a conformally mapped variable:

$$
F_A^{\rm dipole}(Q^2)=\frac{g_A}{(1+Q^2/M_A^2)^2},
\qquad
F_A^{z}(Q^2)=\sum_k a_k z(Q^2)^k.
$$

For type 1, the code interpolates the MAT central-value **cross-section
ratio** histogram *zexpvar* in *Z_Expansion_Reweight_v2126.root* at
$\min(Q^2,8\,\mathrm{GeV}^2)$. The lookup also applies on hydrogen.
For other interaction types it returns 1. The stored cross-section ratio
includes the model calculation behind the calibration. Dividing the two
form factors, or squaring their ratio, would give a different weight.

Kevin's proposed Y=8 uses updated fit coefficients and evaluates
free-nucleon QE cross-section ratios as functions of $E_\nu$, $Q^2$,
and beam sign. It would replace this Y=4 factor. The proposal remains
inactive while the GENIE baseline denominator, treatment of nuclear QE,
and behavior outside the fit domain are clarified. See
[Kevin's technical note](workdir/NucleonAxialFormFactor-TechnicalNote-Kevin.pdf).

### Elastic FSI (Z=1 or Z=2)

FSI are interactions of the outgoing hadrons inside the nucleus. MAT
uses the GENIE event record to identify pre-FSI pions and nucleons, their
kinetic energies, and their subsequent fates. In the elastic-only
configuration, MAT attempts to move probability from the buggy elastic
category to the no-interaction category. The calculator can assign zero
to eligible elastic contributions and increase the no-interaction
contribution through fitted functions of hadron kinetic energy, species,
and nuclear mass. It applies thresholds and combines hadron factors
with multiplicity-dependent rules. For example, it excludes protons
below 125 MeV from the tracked contributions and scales a nucleon's
enhancement to $1+0.70(w_h-1)$ in the two-contribution branch when the
nucleon weight meets the enhancement threshold. No eligible contribution
leaves the event weight at 1. The absorption correction is disabled.

Z=1 passes every interaction type to that calculator. Z=2 passes only QE
(1), RES (2), and 2p2h (8). For DIS and all other types, Z=2 returns 1.
The factor can change the rate of events with an existing final-state
topology. It does not regenerate hadron transport.

### From weights to the CSVs

For events passing all cuts and falling in bin $b$, the rate CSV
stores $N_b=\sum_{i\in b}1$, $S_b=\sum_{i\in b}w_i$, and
$S_{2,b}=\sum_{i\in b}w_i^2$. As a simple example, two selected events
with weights 0.7 and 1.2 give $N_b=2$, $S_b=1.9$, and $S_{2,b}=1.93$.
The square-weight sum is the usual MC counting variance estimate for
independent weighted events under a Poisson counting model. Model
systematic uncertainties require their own variations.

Our provisional cross-section converter multiplies the weighted sum
by the assumed inclusive flux-averaged cross section per nucleon
$\sigma_{\rm assumed}=5.731325\times10^{-38}\ \mathrm{cm^2/nucleon}$
and divides by the eligible input population $N_{\rm norm}$ and the
published bin volume $V_b=\Delta x\,\Delta y\,\Delta z$:

$$
\mathrm{total}_b=\frac{\sigma_{\rm assumed}}{N_{\rm norm}}\frac{S_b}{V_b},
\qquad
\mathrm{unweighted\_total}_b=
\frac{\sigma_{\rm assumed}}{N_{\rm norm}}\frac{N_b}{V_b}.
$$

For the default CH sample, the denominator counts all scanned
$\nu_\mu$ entries on carbon-12 or hydrogen-1 before the CCQE-like
signal cuts and binning. It includes neutral-current events. A capped scan
uses the eligible count from that subset and is a diagnostic estimate.
The legacy inclusive mode uses the full Truth tree count, including for
capped scans.

### Physical normalization in the 2026 MINERvA framework

`MINERvA-101-Cross-Section/ExtractCrossSection.cpp` (function `normalize`)
converts a corrected rate into a cross section by dividing by the
integrated flux, POT, target nucleon count, and bin width. For our three
dimensions this becomes

$$
\frac{d^3\sigma}{dx\,dy\,dz}\bigg|_b =
\frac{10^4 S_b}{\Phi_{\rm m^{-2}/POT}\,POT\,N_{\rm nucleons}\,V_b}.
$$

The factor $10^4$ converts square metres to square centimetres. MAT's
`MacroUtil::CountPOT` sums `Meta/POT_Used` across files, and
`runEventLoop.cpp` obtains the target count using
`TargetUtils::GetTrackerNNucleons`. Its specified volume is 5980–8422 mm
in $z$ with an 850 mm apothem. `util/GetFluxIntegral.cpp` uses the MAT
playlist flux constrained by neutrino–electron scattering, with default
integration limits of 0–100 GeV. The target volume and elemental
composition must correspond to the events included in the numerator.

`GENIEXSecExtract/src/XSecLooper.cxx` provides an independent way to
infer the effective flux exposure from carbon charged-current truth
events. Our implementation in `genie_spline_normalization.py` extends
this method to hydrogen and uses both exposures to construct the desired
CH prediction without a truth fiducial cut.

#### The GENIE inclusive CC reference cross section

The reference cross section $\sigma_t^{CC}(E_\nu)$ is the GENIE v2.12.6
model prediction for inclusive charged-current scattering of a
$\nu_\mu$ on a nucleus of isotope $t$. It is tabulated as a function of
true neutrino energy in
`$MPARAMFILESROOT/data/GENIE/spline_files/gxspl-nuclear-MINERVA_Full_v2126.root`.

| Target | ROOT graph | Mass number $A_t$ | CH nucleon fraction $f_t$ |
| --- | --- | ---: | ---: |
| Carbon-12 | `nu_mu_C12/tot_cc` | 12 | 0.9231 |
| Hydrogen-1 | `nu_mu_H1/tot_cc` | 1 | 0.0769 |

GENIE stores the graph ordinate in units of $10^{-38}$ cm² per nucleus.
We multiply by $10^{-38}$ to obtain cm² and use ROOT's `TSpline3`
interpolation, as in GENIEXSecExtract. The hydrogen spline is also used
by the GENIEXSecExtract free-proton example. The reference selection
requires incoming PDG 14, `mc_current == 1`, target carbon-12 or
hydrogen-1, and excludes `mc_intType == 8`, because the inclusive spline
used for normalization excludes the added 2p2h contribution. Reference
events are counted before the CCQE-like signal cuts, so all eligible CC
interaction channels except type 8 contribute to the exposure estimate.

#### Recovering exposure from the MAD tuple

For an energy bin $j$ between $E_j$ and $E_{j+1}$, of width
$\Delta E_j=0.1$ GeV, the average reference cross section is

$$
\bar\sigma^{CC}_{t,j}=
\frac{1}{\Delta E_j}\int_{E_j}^{E_{j+1}}
\sigma_t^{CC}(E_\nu)\,dE_\nu.
$$

We integrate the cubic spline over each bin using two-point Gaussian
quadrature separately on each spline segment. Let $N_t$ be the number
of target nuclei, $P$ the simulated POT, and $\Phi_j$ the integrated
neutrino flux in bin $j$ in cm⁻² per POT. The expected number of reference
interactions in the bin is approximately

$$
R_{t,j}=N_t P\Phi_j\,\bar\sigma^{CC}_{t,j}.
$$

This approximation uses the uniform energy average of the cross section
within the narrow bin. It is exact for a constant flux density within the
bin. Since the MAD tuple
provides $R_{t,j}$ and GENIE provides $\bar\sigma^{CC}_{t,j}$, the product
$N_t P\Phi_j$ can be inferred directly. Summing the exposure across the
energy spectrum gives

$$
\boxed{\mathcal{E}_t=\sum_j\frac{R_{t,j}}{\bar\sigma^{CC}_{t,j}}
\simeq N_t P\sum_j\Phi_j.}
$$

The units are nuclei/cm². The exposure includes the unknown target
count, simulated POT, and integrated flux in a single quantity. Since
$R_{t,j}$ is already an integrated count per energy bin, each term in
the sum already includes the energy-bin width. For example, 1000
reference events in a bin with an average cross section of $5\times
10^{-37}$ cm²/nucleus give an exposure of $2\times10^{39}$ nuclei/cm²
in that bin. The nucleon exposure for isotope $t$ is $A_t\mathcal E_t$.

#### From the exposure to the CCQE-like cross section

For a rate $S_{b,t}$ on target $t$ with mass number $A_t$ and CH nucleon
fraction $f_t$, the converter first calculates the differential cross
section per nucleon for each target isotope and then combines them.

$$
\frac{d^3\sigma_t}{dx\,dy\,dz}\bigg|_b
=\frac{S_{b,t}}{A_t\mathcal E_t V_b}.
$$

$$
\frac{d^3\sigma_{CH}}{dx\,dy\,dz}\bigg|_b =
\frac{1}{V_b}\sum_{t\in\{C,H\}}f_t\frac{S_{b,t}}{A_t\mathcal E_t}.
$$

The CH nucleon fractions are specified by our GENIE target composition.
The expected interaction-count ratio depends on the isotope-dependent
cross sections as well as the target abundance. The estimator assumes
the sampled flux spectra for the two isotopes represent the intended
beam. The independent carbon and hydrogen exposures give a check of this
assumption. The reference cross section is a GENIE model prediction,
so the method calibrates the MC exposure using the same generator that
produced the MAD event sample. The signal rates include all selected
interaction channels, including 2p2h.

#### Generated and corrected flux exposures

Raw GENIE v2 rates sample the generated flux. The full v4.4.1 weight
includes the MAT central-value flux correction. The reference spectra
recorded during extraction are

$$
R^{\rm gen}_{t,j}=\sum_{i\in(t,j)}1,\qquad
R^{\rm corr}_{t,j}=\sum_{i\in(t,j)}w_i^{\rm flux}.
$$

Their exposure estimates are

$$
\mathcal E_t^{\rm gen}=\sum_j\frac{R^{\rm gen}_{t,j}}{\bar\sigma^{CC}_{t,j}},
\qquad
\mathcal E_t^{\rm corr}=\sum_j\frac{R^{\rm corr}_{t,j}}{\bar\sigma^{CC}_{t,j}}.
$$

Let $N_{b,t}$ denote the unweighted signal event count and $S_{b,t}$
the sum of the full CV weights in signal bin $b$ on isotope $t$.
Only the flux factor enters the corrected reference sample. The RPA,
2p2h, GENIE pion, axial form factor and FSI corrections enter the signal
numerator. Consequently the nominal and full-tune CH predictions are

$$
\left(\frac{d^3\sigma_{CH}}{dx\,dy\,dz}\right)_b^{\rm GENIEv2}
=\frac{1}{V_b}\sum_t\frac{f_t N_{b,t}}{A_t\mathcal E_t^{\rm gen}},
$$

$$
\left(\frac{d^3\sigma_{CH}}{dx\,dy\,dz}\right)_b^{\rm v4.4.1}
=\frac{1}{V_b}\sum_t\frac{f_t S_{b,t}}{A_t\mathcal E_t^{\rm corr}}.
$$

A reduction in the flux lowers both the weighted signal rate and the
integrated exposure. A common constrained-flux comparison could instead
apply the flux correction to both the nominal and tuned event rates.
This would be a comparison of interaction models averaged over the same
neutrino spectrum.

#### Spline coverage and numerical validation

All observed reference energy bins are included, consistent with the
signal's lack of an explicit neutrino-energy cut. The GENIE splines end at
100 GeV. For higher-energy reference events, the converter extrapolates
linearly using the slope between the final two spline knots and reports the event count and fractional
exposure in the affected bins. At low energies, the cubic spline can
undershoot zero near the interaction threshold. If a populated reference
bin has a nonpositive average cross section, the converter pools its
counts with the next occupied energy bin until the combined interval has
a positive average. The same summed counts and energy-averaged reference
cross section then enter the exposure calculation. The conversion report
records these merged intervals, their reference counts, and exposure
contributions. Signal event selection and the published signal bins are
independent of this reference-bin merging. Bins below spline coverage and
remaining bins without a positive reference average raise an error.

The ten-file minervame1A validation processed 5,441,363 Truth entries
and produced the following exposure estimates (nuclei/cm²).

| Target | Reference events | Generated exposure | Corrected exposure | Corrected/generated |
| --- | ---: | ---: | ---: | ---: |
| Carbon-12 | 2,185,828 | $4.374831\times10^{42}$ | $3.665914\times10^{42}$ | 0.837955 |
| Hydrogen-1 | 119,100 | $4.343726\times10^{42}$ | $3.640029\times10^{42}$ | 0.837997 |

The generated exposures differ by 0.7%, consistent with the approximately
equal numbers of carbon and hydrogen nuclei expected for CH. Both flux
ratios are close to the independent MAT minervame1A integral ratio
0.83862 over 0–100 GeV in `workdir/qe_debug/me1a_flux_integrals.json`.
One carbon reference event is in the 101.3–101.4 GeV bin. Its extrapolated
contribution is $3.32\times10^{-8}$ of the corrected carbon exposure.

For the ten-file validation, all selected signal events were on carbon.
The CH normalization factors for those events are
$1.75835\times10^{-44}$ cm²/nucleon per nominal event and
$2.09839\times10^{-44}$ cm²/nucleon per unit of full CV weight, before
division by the 3D bin volume. For example, the `q0qeemusumtp` grid
contains 302,913 nominal events and a tuned weight sum of 254,336.15.
Multiplying by the respective normalization factors gives the integrated
cross sections $5.32628\times10^{-39}$ and $5.33695\times10^{-39}$
cm²/nucleon. The tuned normalization factor is 15.9% higher than the
previous assumed normalization for the same sample.

| PRL Errata grid | Data | GENIE v2, spline normalization | v4.4.1, assumed normalization | v4.4.1, spline normalization |
| --- | ---: | ---: | ---: | ---: |
| `q0qeemusumtp` | 5.646 | 5.326 | 4.604 | 5.337 |
| `ptpzsumtp` | 5.805 | 5.451 | 4.708 | 5.457 |

The table gives cross sections integrated over the respective published
bins in units of $10^{-39}$ cm²/nucleon. The rate CSVs match the previous
ten-file extraction, and the channel sums close in every cross-section
bin. The rate and cross-section `run_report.json` files retain the
reference histograms, per-isotope exposures, CH fractions, and high-energy
tail diagnostics for verification with a longer playlist.

The subsequent 100-file run processed 54,691,723 Truth entries. The
hydrogen reference bin at 0.3–0.4 GeV contained one event and had a
negative cubic-spline average. Pooling it with 0.4–0.5 GeV gave 11 reference
events and an average cross section of $1.1240\times10^{-40}$ cm² per
hydrogen nucleus. The combined interval contributes 0.226% of the
generated hydrogen exposure. The full sample has zero selected hydrogen
signal events. The carbon and hydrogen exposure estimates were
$4.35691\times10^{43}$ and $4.32942\times10^{43}$ nuclei/cm², with
corrected/generated ratios of 0.837983 and 0.838063 respectively. The
signal rate CSVs agree with the previous 100-file rate extraction. The
integrated spline-normalized nominal and tuned cross sections in units
of $10^{-39}$ cm²/nucleon are 5.309 and 5.324 for `q0qeemusumtp`, and
5.435 and 5.447 for `ptpzsumtp`.

#### Run the spline normalization

The spline method needs isotope-specific rates and reference spectra
that older exports do not contain.

Use the new full-sample workflow from the repository root after loading
GENIEstudy and the 2026 MAT setup:

```bash
bash runone.sh --compare-long-spline
```

This reads `workdir/longMC.txt` and writes the two CSV grids and both
comparison PDFs with a separate `_spline_Nfiles` tag, where `N` is the
number of input files. To extract a bounded
diagnostic, add `--spline-reference` to the rate extractor and use a new
output directory with `--max-entries`. Then convert that directory with
`--normalization genie-spline`. For example:

```bash
release=/exp/minerva/app/users/zihaolin/REWEIGHTworkdir/Valencia/PRL_PRD_data_release_Ziggy/PRL_Errata_release
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B extraction/src/extract_event_rates.py \
  --playlist-file workdir/shortMC.txt --config extraction/config.json \
  --playlist minervame1A --release-dir "$release" --tune 4.4.1 \
  --signal-definition dan-either-muon --truth-sample numu-ch --max-entries 1000 \
  --spline-reference --mec-weight-components --output workdir/rates_spline_diagnostic
python -B extraction/src/extract_prl_cross_sections.py --rates-dir workdir/rates_spline_diagnostic \
  --normalization genie-spline --output workdir/xsec_spline_diagnostic
```

The report records the generated and corrected exposures and the two
isotope contributions to the normalization. Unit weights and standalone
FSI or low-recoil 2p2h weights use the generated-flux exposure. Full tune
weights use the corrected-flux exposure. The original `--compare-long`
and `--normalization assumed` workflows remain available for comparison.

## Extract event rates on the PRL Errata grids

The default tune is `4.4.2`. Its elastic FSI correction applies to QE,
RES, and 2p2h (GENIE types 1, 2, and 8). Pass `--tune 4.4.1` for
the unrestricted elastic FSI calculation. Both versions use the MAT Y=4
axial z-expansion. The selected tune is recorded in the run report.

The default input population is **numu-ch**. It requires generator-level
neutrino PDG 14 and target $(Z,A)=(6,12)$ or $(1,1)$ at any true vertex.
For a geometry comparison, **--truth-sample numu-ch-tracker** additionally
requires $5980\le z\le8422$ mm and the 850 mm apothem hexagon from the 2026
MAT tutorial. **--truth-sample inclusive** uses the earlier all-material
population. The run report records the chosen population, any vertex cut,
and the per-file isotope counts for target-restricted modes.

Use `--truth-sample numu-c12` for carbon-12 only at any true vertex.
The report's normalization population then counts only generated
muon-neutrino interactions on carbon-12 before the signal cuts. The
conversion defaults to `5.41e-38 cm²/nucleon`, estimated from the
carbon-12 (`tgta == 12`) subset of the GENIE v2 CH NUISANCE sample.
Use `--total-xsec` to override it.

The default **--signal-definition dan** requires a $\nu_\mu$ charged-current
event with a forward $\mu^-$ at $\theta_\mu<20^\circ$ relative to the beam.
It checks the post-FSI particle record for muons of that charge, protons,
neutrons, and photons below 10 MeV, retaining the two legacy nuclear
bookkeeping codes. The truth selection requires a final-state $\mu^-$ and
allows any number of final-state protons and neutrons, including zero.
Events with no final-state protons enter with $\sum T_p=0$. The two-track
minimum applies only to the optional BDT paper reco cuts.
The photon ceiling comes from the PRL Errata release.
Following Dan's clarification, there are no explicit $E_\nu$, $E_\mu$,
muon-momentum, or $p_\parallel$ cuts. The published histogram boundaries
still govern which selected events enter each CSV. For example, an event
below the first $p_\parallel$ edge can pass the signal and fall outside
the longitudinal-momentum grid. Use **--signal-definition config** to
apply the selection in the supplied JSON instead. The run report records
the effective selection.

For the adapted BDT paper selection, use
`--truth-sample numu-ch --signal-definition bdt-paper`. This applies
the C++ neutrino, charged-current, and meson cuts on the `Truth` tree,
allows photons below 10 MeV, and uses either carbon-12 or hydrogen-1.
There is no extra truth-angle or fiducial cut. Use `--truth-sample numu-c12`
for a carbon-only comparison. `runone.sh` uses the Dan signal for the
CH truth cross sections.

To test the ten reco cuts, add `--reco-cuts` and use a fresh output directory.
That run reads `MasterAnaDev`, applies the same truth signal and the
reco cuts, and bins the surviving events in **truth** variables. Its CSVs
are selected MC rates. Cross-section conversion needs the appropriate
efficiency correction. The local multiplicity cut requires at least two
tracks, correcting the reversed comparison in the source header. The containment
parameter is 1100 mm, and the hybrid-node parameter
is 10. Proton-node vectors too short for the source cut are reported
separately instead of indexing past the vector.

After activating GENIEstudy and sourcing the 2026 setup below, set `mc` to
the approved local master tuple and run:

```bash
release=/exp/minerva/app/users/zihaolin/REWEIGHTworkdir/Valencia/PRL_PRD_data_release_Ziggy/PRL_Errata_release
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B extraction/src/extract_event_rates.py \
  --input "$mc" --config extraction/config.json \
  --playlist minervame1A --release-dir "$release" --max-entries 1000 \
  --output workdir/rates_prl_errata_check
```

Use a fresh output directory for each run. Both CSVs follow the published
boundary columns and row order. Per bin they report the raw count, sum of
CV weights for the selected tune, and sum of squared CV weights. These sums have no bin-volume
or cross-section normalization. The JSON report gives the cut flow, input,
and scan coverage.

For multiple master tuples from the same beam playlist, replace
`--input "$mc"` with `--playlist-file workdir/shortMC.txt`. Each text file lists
one local ROOT path per line. Repeat `--playlist-file` to read multiple lists.
Relative ROOT paths are resolved against the list's directory. Duplicate
inputs are rejected. Omit `--max-entries` for an approved full scan or use
it to cap each file for a diagnostic. The normalization pools the eligible
counts from all the input files.

The channel columns partition the selected signal. `true_ccqe` is GENIE
interaction type 1 and `true_2p2h` is type 8 on any selected target. Among
the remaining events, `true_pion` requires a pre-FSI status-14 pion or a
status-1 pion in a coherent event. `other` contains the remaining events.
The converter checks that the four channel weights sum to the tuned total
in every bin. `plot_prl.py` draws the CCQE, 2p2h, and pion columns.

`--bdt off` is the default. `--bdt on` stops before processing because
the prescription for combining Valencia-exclusive BDT and the MAT 2p2h
correction is still open.

To convert an existing rate run and plot the result:

```bash
python -B extraction/src/extract_prl_cross_sections.py --rates-dir workdir/rates_prl_errata_check \
  --output workdir/xsec_prl_errata
python -B ../minerva_3dxsec/comparison/plot_prl.py \
  --mc-dir workdir/xsec_prl_errata --output workdir/prl_tune_overlay.pdf
```

For CH, the legacy `--normalization assumed` converter uses the assumed inclusive cross section of
`5.731325e-38 cm²/nucleon`, the normalization population in the rate report,
and each published bin volume. `--total-xsec` overrides the assumed cross section. The plotter reads
the tuned prediction from `total`. The CSV also contains `unweighted_total`
and marks unavailable interaction components in older rate files with `nan`.

## Nominal GENIE v2 from MAD

Run `bash runone.sh --unweighted` in the configured environment to extract
and plot the nominal CH result from `workdir/shortMC.txt`. It uses the MAD
`Truth` tree, CH selection at any vertex, and the charged-current
post-FSI signal with photons below 10 MeV. The `final-state` signal
uses no truth-angle cut. All event weights are one and the converter
uses the same provisional CH normalization as the tuned run.
To isolate just the weight difference from the earlier v4.4.1 result,
combine `--unweighted` with `--signal-definition dan` in the extractor.

Run `bash runone.sh --compare` for a paired GENIE v2 and v4.4.1 overlay.
One scan fills the nominal and tuned channel histograms on identical
CH events using the Dan truth signal. The converter preserves both sets
of cross-section columns. `plot_mad_tune_comparison.py` draws nominal
curves dashed and tuned curves solid. The comparison PDF
`prl_GENIEv2_vs_v441_CH_noFV_dan_mec_pairs.pdf` includes separate pre-FSI
2p2h `pn` and `pp` curves. The extraction identifies the pair by the
particle IDs of the two status-14 daughters of the same outgoing
GENIE MEC cluster. The signal and binning still use the post-FSI event.
The inclusive 2p2h curve includes both pairs and any remaining 2p2h events.
The CSVs include the remainder as `true_2p2h_other_pair` and its
unweighted counterpart. Older exports support the original four curves
and can be paired via `--nominal-dir`. The plot labels differences in cuts.

Run `bash runone.sh --compare-qe-fsi-only` to test v4.4.1 with elastic FSI
applied only to true QE (GENIE interaction type 1). The extractor option
is `--fsi-qe-only`. This variant uses the same CH truth selection and
pre-FSI pair curves as `--compare`. The run report records the FSI
interaction types, and the PDF
`prl_GENIEv2_vs_v441_CH_noFV_dan_mec_pairs_qe_fsi_only.pdf` identifies
the QE-only FSI variant in its legend.

Run `bash runone.sh --compare-mec-weights` to compare the four 2p2h weight
choices with either final-state muon charge accepted. This keeps
`nu_mu` CC on C12 or H1, the truth muon-angle cut, the final-state particle
cuts with either muon sign allowed, and zero minimum nucleon multiplicity.
The primary muon supplies the true energy and angle as before. In the rare
case only the opposite-charge muon remains in the final state, its
longitudinal momentum is also taken from the primary lepton for consistent
kinematics. The report counts selected events admitted by the charge
relaxation, by interaction channel and 2p2h pair.

The PDF `prl_v441_CH_noFV_dan_either_muon_mec_weights.pdf` contains
separate inclusive, pre-FSI pn, and pre-FSI pp sections for both PRL grids.
Each compares unit weights, the elastic FSI factor alone, the low-recoil
2p2h factor alone, and the full v4.4.1 weight including flux. The standalone
weights share the same nominal cross-section conversion and input event set.

For the extended sample, run `bash runone.sh --compare-long` after preparing
`workdir/longMC.txt` with unique MAD tuple paths from playlist minervame1A. It uses
the same either-charge Dan CH Truth selection and full v4.4.1 weights as
the component study. One scan produces the rates and cross-section CSVs
for both PRL grids, plus the usual data/MC overlay
`prl_GENIEv2_vs_v441_CH_noFV_dan_either_muon_longMC.pdf` and the standalone
2p2h component comparison
`prl_GENIEv2_vs_v441_CH_noFV_dan_either_muon_longMC_mec_weights.pdf`.

## Apply the available tune components to a GENIE v2 NUISANCE flat tree

With GENIEstudy and the 2026 MAT setup loaded, set `flat` to a nominal
GENIE v2 NUISANCE ROOT file and `release` to the PRL Errata release directory:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B extraction/src/extract_nuisance_tune.py \
  --input "$flat" --config ../minerva_3dxsec/grid_workflow/config.json \
  --release-dir "$release" --max-entries 25000 \
  --output workdir/nuisance_geniev2_check
```

The extractor applies the v4.4.1-style truth signal using the flat tree's
beam-frame muon and post-FSI particles. It applies the MAT central-value
low-recoil 2p2h, NX RPA, and Y=4 QE axial weights. The usual GENIE v2
flat tree lacks the pion dial arrays and intranuclear record needed for
the remaining generator corrections. The output is a **partial tune**.
It uses the flat tree's existing flux and `fScaleFactor` directly.
Capped scans keep the native scaling. For a CH input, `--target c12`
selects the carbon contribution with that input's normalization.
The CSV column `total` contains the partial tune and
`unweighted_total` contains the nominal prediction.

## Run the GENIE v2 Valencia-exclusive BDT interface

From the repository root on a GPVM, set `mc` to the approved local master
tuple path, then run:

```bash
source /exp/minerva/app/users/zihaolin/activate_GENIEstudy.sh
source /exp/minerva/app/users/zihaolin/MINERvA101_2026/ZihaoWD/setup.sh

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B extraction/src/valencia_bdt.py \
  --input "$mc" --playlist minervame1A --max-entries 1000 \
  --bdt-repo /exp/minerva/app/users/zihaolin/REWEIGHTworkdir/BDTReweight \
  --model-dir /exp/minerva/data/users/zihaolin/MC_outputs/bdtreweighters_json \
  --output workdir/valencia_features_1000.csv
```

Use a new CSV name for each run. The scan exports matched charged-current
`nu_mu` carbon-12 MEC candidates with `0 < Enu <= 20 GeV` before the
3D signal cuts. The status-14 outgoing nucleons must share a status-3 GENIE
MEC cluster parent. The muon must be the primary neutrino daughter. The
master tuple's post-FSI particles are used for the separate 3D signal cuts.

The GENIE v2 JSON input order is the three momentum components of the leading
proton, the three components of the second nucleon, muon `py` and `pz`,
`Enu`, and `Emiss`. The second nucleon is the lower-energy proton for
`pp` and the neutron for `pn`. The code uses the existing BDT repository's
reaction-frame transform directly on the vertex momenta in GeV/c. In this
frame the muon has `px = 0`. Energies are in GeV. The adapter uses
`Emiss = q0 - sum(E_proton - 0.938272 GeV)` with pre-FSI protons only.
The CSV also records `q0`, `q3`, and the vertex muon energy. The dedicated
GENIE v2 models use ten inputs. The GENIE v3 SuSAv2 models use a different
training contract.

For Python integration, construct `ValenciaBDT(repo, pp_json, pn_json)`,
then call `features(tune.universe_at(entry))`. It returns `None` for
unmatched entries. For a matched event, `factor(features)` returns the raw
JSON prediction and the factor after the existing above-20 reset to unity.
The factor CSV is a diagnostic before any sample-wide shape normalization
or combination with the MAT low-recoil 2p2h correction. The rate extractor
uses the selected tune's CV weights alone.
