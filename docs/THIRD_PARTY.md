# Data attribution and upstream software

The processed Cuomo inputs are derived from [Cuomo's Zenodo record 3625024](https://zenodo.org/records/3625024), distributed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). Attribution: Anna S. E. Cuomo and colleagues, associated with the 2020 Nature Communications differentiation study. Changes here include metadata matching, SNP-to-gene selection, shared filtering, count-matrix conversion and analysis-specific masking. Public source identifiers are preserved.

Small upstream source snapshots are included so that the original baseline/native compilation paths can be inspected:

| Software | Upstream | Source commit | License |
| --- | --- | --- | --- |
| scDALI | https://github.com/PMBio/scdali | 2dce2048458b11ae20f7792cb670a583f56f8f67 | BSD 3-Clause; see bundled LICENSE |
| DAESC | https://github.com/gqi/DAESC | af260814982775f8c361e53fb738f637f08857c0 | GPL-2; see bundled DESCRIPTION and COPYING |
| chi2comb | https://github.com/limix/chi2comb | b79cf68154464ba85af1a782aa2a5ca25901d9d2 | MIT; see bundled LICENSE.md |
| airpart | https://bioconductor.org/packages/airpart/ | Historical version 1.20.0 installed separately | Upstream package license applies |

Upstream software retains its own licenses and authorship. The airpart compatibility adapter is project code and is documented in the statistical methods. No blanket new license is assigned to third-party figures, papers or the author's entire presentation. Reference articles are linked rather than copied as full-text PDFs.

The manuscript, original project implementations and presentation are attributed to Adrian Chalco. The repository follows the organizational style of the author's tandem-repeat project; its private data and results are not included.
