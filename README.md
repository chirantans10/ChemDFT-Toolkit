# ChemDFT Toolkit

An early-stage, local command-line toolkit for experimental chemists using Gaussian DFT calculations. No Gaussian executable or paid dependency is required to inspect existing logs. Python 3.10+ is required.

## Quick start

Open Terminal in this folder and run:

```sh
python3.12 -m unittest discover -s tests -v
python3.12 chem_dft.py analyze examples/demo_freq.txt examples/demo_sp.txt
python3.12 chem_dft.py analyze examples/demo_freq.txt --csv summary.csv
```

The examples are fabricated text fixtures, not actual scientific results. For real data, replace the paths with your local single-job Gaussian `.log` files. CSV export refuses to overwrite an existing file.

## Composite energies

For DFT optimization/frequency and separate higher-level DFT single-point calculations:

`G_composite = E_SCF(SP) + Gibbs_thermal_correction(Opt/Freq)`

`Delta G‡ = G_TS - G_R`; `Delta G_rxn = G_P - G_R`. Differences are converted from Hartree to kcal/mol using 627.509474.

```sh
python3.12 chem_dft.py compare \
  --r-freq reactant_freq.log --r-sp reactant_sp.log \
  --ts-freq ts_freq.log --ts-sp ts_sp.log \
  --p-freq product_freq.log --p-sp product_sp.log \
  --verified-pairs
```

Only use `--verified-pairs` after manually checking that each SP geometry matches its optimization/frequency geometry; atom identities, composition, charge, multiplicity, explicit solvent count and calculation protocols are consistent; thermal conditions match; and the TS mode and IRC endpoints establish the intended reaction. Atom count, charge and multiplicity checks do NOT prove composition or geometry identity. Compare epimers and solvation models independently. Relative energies across different molecular stoichiometries require an appropriate thermodynamic cycle.

## Current limitations

- Prototype, tested with synthetic fixtures only; not validated on actual Gaussian output yet. Inspect each result against the original log before scientific use.
- Intended for conventional single-job DFT Opt/Freq and separate SP logs with standard Gaussian text output. Multi-job/Link1 logs, alternative electronic methods, constrained or partial frequencies, repeated analysis blocks, and unconventional termination formats are outside scope. Not all unsupported formats can be detected automatically.
- The script extracts printed fields; it does not establish convergence or mechanistic validity beyond limited checks. Imaginary-mode count is not proof of a transition state. Low-frequency warnings use a heuristic threshold of 50 cm^-1, not a thermochemical correction. No quasi-harmonic or standard-state corrections are applied.
- Temperature, solvent, method, basis set, atom identities, geometry matching and IRC validation are manual checks. No automated geometry export or SLURM support yet.
- Parsing is standard-library only in this version; cclib integration is a possible future enhancement.

## Contributing

Reproducible bug reports and openly shareable, non-confidential test examples are welcome. Do not submit unpublished structures, proprietary Gaussian executables, licence files, private credentials or HPC account details. Check institutional policies before releasing research-associated code or data.

## Licence

Proposed MIT licence; review the copyright attribution and institutional policy before publishing. See LICENSE.
