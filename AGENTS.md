# MINERvA Tune MC v4.4.1 python reweighter

- Follow the global MINERvA computing and approval rules. Use one CPU thread and small, bounded local checks. Obtain approval for full sample scans, PNFS writes, grid operations, and changes to physics definitions, cuts, binning, weights, or normalization.

- For this project, develop and test under /exp/minerva/app/users/zihaolin/projects; files outside of this directory are read-only.

- Inspect how the MINERvA Analysis Toolkit (MAT) cpp framework implement reweights to produce MINERvA's state-of-art MC, MINERvATuneV4.4.1, out of GENIE v2 events. Make a python equivalent.

- Definition of MINERvA v4.4.1 (reweighted from GENIE v2): MINERvA is interested in a theory-driven robust description of our data. Sometimes an empirical tune is the best we can do in the short term while we find or implement better theory input And almost always, either method to make our simulation better describe the data makes for a better, less biased unfolded cross section. Papers and plots that use a particular tune refer to it by a numerical code described below. Some papers and plots use a tune that is described in words and math, but do not have an entry in the list of tunes, or start with a tune but augment it in a specific way. We do not assert that any of these tunes are nature, only that they have been essential to making progress. Code to implement these tunes is part of the code release in GitHub. Tunes have a format vX.Y.Z and are not cumulative (Y=4 does not imply 1,2,3). Meaning:

* X=1 The original tune. Valencia RPA applied to QE (RFG), non-resonant pion production reduction, low recoil fit (LE) applied to Valencia 2p2h
At first, this tune seemed to describe a lot of our results.  As our analyses progressed deeper into the physics, it revealed shortcomings of such a simple approach.  Individual modifications of QE, 2p2h, and Delta resonance events are a superior way to approach the data.

* X=2 Same as 1 but includes the Stowell et. al (MINERvA) GENIE pion tune low Q2 suppression
This empirical tune reduces the low Q2 part of the cross section for both neutrino and anti-neutrino single-pion events, especially Delta production. There are indications that the needed magnitude is not the same for all channels. In fact, there are hints that a suppression isn’t the right physics to describe all of the magnitude, a shift in kinematics (see X=3 below) may account for some of what this empirical tune does.

* X=3 Replace Valencia 2p2h with SuSA 2p2h, non-resonant pion production reduction, QE is still RFG with RPA correction from Valencia but has enhanced Bodek-Ritchie tail, removal of 25 MeV from Eavail in pion events with protons in the final state
MINERvA helped pioneer the use of the SuSA by generating a sample of Valencia 2p2h out to q3 = 2.0 GeV (back porting code to GENIE2) then using a reweight technique. The change to the Bodek Ritchie tail enhances the SRC component in the single dimension of initial nucleon momentum. It has noticeable affects on observables that correlate withenergy and momentum transfer.

* X=4 Same as 1 but includes the full pion bubble chamber fit, CCNormRes increased to 1.15 (from 1) and MaRES set to 0.94. Also includes full treatment of the correlations between MaRES and CCNormRes in the fit

* Y=1 Normalization change of coherent pion production Epi

* Y=2 Normalization change of coherent pion production using the angle and E pi distributions (ME)

* Y=3 A. Bercellie low Q2 pion production suppression (and high Q2 enhancement see docDB 30137) and normalization of coherent pion production using the angle and E pi distributions (ME), usually also diffractive weight.

* Y=4 Replace dipole form of the axial form factor of QE with the Meyer et. al. z-expansion

* Y=5 Replace QE RFG nuclear model with NuWro SF

* Y=6 Same as 3 but also includes the M. Sultana low pion kinetic energy weight.

* Y=7 Same as 6 but also includes the Ben-Ever Q2-Tpi tune.

* Z=1 Bug Fix of elastic FSI for pions and protons(turning them to noFSI events)

- Remotely on https://github.com/MinervaExpt, you can find a few repositories that contains the implement of these reweights in cpp: MAT, MAT-MINERvA. But the implementations are sitting here and there, developed by different people at different times. So it's important to pick up which reweights together correspond to MnvTuneV4.4.1 exactly. Locally, under /exp/minerva/app/users/zihaolin/MINERvA101_2025, you will find copies of the above two repo. I once develop my toy MINERvA numu-CH CCQE-like selection under /exp/minerva/app/users/zihaolin/MINERvA101_2025/runEventLoop.cpp. FYI: to run, I always do the following to set up:
* source /exp/minerva/app/users/zihaolin/activate_GENIEstudy.sh # we've worked with this conda env; it should contain root v6 and python libraries required.
* export CODE="/exp/minerva/app/users/zihaolin/MINERvA101_2025"
* export DOCS="/exp/minerva/data/users/zihaolin/MINERvA101_2025"
* source /exp/minerva/app/users/zihaolin/MINERvA101_2025/opt/bin/setup.sh # you can look up what it does there to understand the environment.

- MAT run MC selection on MINERvA's processed root files of GENIEv2, known as master tuples. We can test with this one (21GB): /pnfs/minerva/persistent/OpenData/MediumEnergy_FHC/MC/StandardMC/Playlist1A/MasterAnaDev_mc_AnaTuple_run00110000_Playlist.root.
- Master tuples might need MAT libraries to read. See MAT-MINERvA/python/PlotUtils/LoadMATMINERvALib.py for example.
- Master tuple contains a lot more entries than NUISANCE flattree tuples. One question: is it possible to reweight to V4.4.1 using NUISANCE tuple? I assume yes, since these reweights only depend on a few kinematics of the event. This is a question for the future, don't spend resources on it until I approve.
- I copied another colleague's V4.3.1 reweight header file at MnvTuneV431.h. It's not exactly V4.4.1, but close enough. We can start develop the equivalent python code of it and later move to V4.4.1 later.
- Useful reweighter cpp files might be under https://github.com/MinervaExpt/MAT-MINERvA/tree/main/weighters or https://github.com/MinervaExpt/MAT/tree/main/PlotUtils, I'm not sure.
- Ultimately, I want to use this python framework to extract the 3D cross section like we did with our other project; this time it's MnvTuneV4.4.1, where 2p2h is using MINERvA's special reweight.



