#!/usr/bin/env python3
"""Small, conservative Gaussian DFT log reader for single-job calculations."""
import argparse
import csv
import re
import sys
from pathlib import Path

HARTREE_TO_KCAL = 627.509474
NUM = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?'

def number(s):
    return float(s.replace('D', 'E').replace('d', 'e'))

def parse(path):
    path = Path(path)
    text = path.read_text(encoding='utf-8', errors='replace')
    normal = list(re.finditer(r'^\s*Normal termination of Gaussian', text, re.M))
    errors = list(re.finditer(r'^\s*Error termination', text, re.M))
    # Gaussian prints a specific banner when starting an additional Link1 job.
    if len(normal) > 1 or re.search(r'Link1:.*proceeding to internal job step|^\s*--Link1--\s*$', text, re.M | re.I):
        raise ValueError(f'{path}: multiple jobs detected; split into individual logs first')
    def values(pattern):
        return [number(x) for x in re.findall(pattern, text, re.M)]
    def last(pattern):
        vals = values(pattern)
        return vals[-1] if vals else None
    scf = last(r'SCF Done:.*?=\s*(' + NUM + r')')
    corr = last(r'Thermal correction to Gibbs Free Energy=\s*(' + NUM + r')')
    gibbs = last(r'Sum of electronic and thermal Free Energies=\s*(' + NUM + r')')
    frequencies = [number(v) for line in re.findall(r'^\s*Frequencies\s+--\s+([^\n]+)', text, re.M) for v in re.findall(NUM, line)]
    # Repeated thermochemistry or frequency analyses are ambiguous.
    if len(values(r'Thermal correction to Gibbs Free Energy=\s*(' + NUM + r')')) > 1:
        raise ValueError(f'{path}: repeated thermochemistry blocks; unsupported')
    completed = False
    # The strict end check tolerates trailing whitespace only; Gaussian's normal
    # termination line includes the timestamp on the same line.
    if normal and not errors:
        completed = not text[normal[-1].end():].partition('\n')[2].strip()
    charge_mult = re.findall(r'Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)', text)
    atoms = re.findall(r'\bNAtoms=\s*(\d+)', text)
    neg = [f for f in frequencies if f < 0]
    return dict(file=str(path), normal_termination=completed,
                optimization_completed=bool(re.search(r'Optimization completed\.', text)),
                scf_hartree=scf, gibbs_correction_hartree=corr, gibbs_hartree=gibbs,
                frequency_count=len(frequencies), imaginary_count=len(neg) if frequencies else None,
                imaginary_frequencies_cm1='; '.join(str(x) for x in neg),
                soft_modes_count=sum(abs(f) < 50 for f in frequencies) if frequencies else None,
                atom_count=int(atoms[-1]) if atoms else None,
                charge=int(charge_mult[-1][0]) if charge_mult else None,
                multiplicity=int(charge_mult[-1][1]) if charge_mult else None)

def composite(freq, sp, expected_imag):
    for data in (freq, sp):
        if not data['normal_termination'] or data['scf_hartree'] is None:
            raise ValueError(f"{data['file']}: missing SCF energy or normal termination")
    if not freq['optimization_completed']:
        raise ValueError(f"{freq['file']}: optimization completion not found")
    if freq['gibbs_correction_hartree'] is None or freq['gibbs_hartree'] is None:
        raise ValueError(f"{freq['file']}: missing thermochemistry")
    if freq['imaginary_count'] != expected_imag:
        raise ValueError(f"{freq['file']}: expected {expected_imag} imaginary modes")
    if sp['frequency_count'] or sp['optimization_completed']:
        raise ValueError(f"{sp['file']}: expected a standalone single-point log")
    for field in ('atom_count', 'charge', 'multiplicity'):
        if freq[field] is None or freq[field] != sp[field]:
            raise ValueError(f"{field} missing or inconsistent in {freq['file']} and {sp['file']}")
    if abs(freq['scf_hartree'] + freq['gibbs_correction_hartree'] - freq['gibbs_hartree']) > 0.000005:
        raise ValueError(f"{freq['file']}: SCF plus Gibbs correction disagrees with printed Gibbs energy")
    return sp['scf_hartree'] + freq['gibbs_correction_hartree']

def relative_energies(r, ts, p):
    return (ts-r)*HARTREE_TO_KCAL, (p-r)*HARTREE_TO_KCAL

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest='command', required=True)
    a = sub.add_parser('analyze', help='Summarize single-job Gaussian logs')
    a.add_argument('logs', nargs='+', type=Path)
    a.add_argument('--csv', type=Path)
    b = sub.add_parser('compare', help='Composite R/TS/P energies; DFT only')
    for species in ('r', 'ts', 'p'):
        for job in ('freq', 'sp'):
            b.add_argument(f'--{species}-{job}', type=Path, required=True)
    b.add_argument('--verified-pairs', action='store_true', required=True,
                   help='Confirm manually verified geometries, composition, methods, solvation, temperature and TS connectivity')
    args = ap.parse_args()
    try:
        if args.command == 'analyze':
            data = [parse(f) for f in args.logs]
            for row in data:
                print('\n'.join(f'{k}: {v if v is not None else "not found"}' for k,v in row.items()), '\n')
            if args.csv:
                with args.csv.open('x', newline='') as f:
                    writer = csv.DictWriter(f, fieldnames=list(data[0]))
                    writer.writeheader(); writer.writerows(data)
        else:
            groups = [(parse(getattr(args, s+'_freq')), parse(getattr(args,s+'_sp'))) for s in ('r','ts','p')]
            for field in ('atom_count','charge','multiplicity'):
                if len({f[field] for f, _ in groups}) != 1:
                    raise ValueError(f'{field} differs across R/TS/P')
            energies = [composite(f, sp, imag) for (f, sp), imag in zip(groups, (0,1,0))]
            for species, (f, _), e in zip(('R','TS','P'), groups, energies):
                print(f'{species}: G composite = {e:.9f} Eh')
                if f['soft_modes_count']:
                    print(f'  Warning: {f["soft_modes_count"]} mode(s) with |frequency| < 50 cm^-1; inspect manually.')
            barrier, reaction = relative_energies(*energies)
            print(f'Activation free energy: {barrier:.3f} kcal/mol')
            print(f'Reaction free energy:   {reaction:.3f} kcal/mol')
            print('Conditional on user-verified geometry pairing and consistent thermochemical protocol.')
    except (OSError, ValueError) as exc:
        ap.exit(2, f'Error: {exc}\n')

if __name__ == '__main__':
    main()
