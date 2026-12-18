#!/usr/bin/env python3
"""Parser tests and modern regression gates."""
import argparse
import re
import subprocess

import pandas as pd

from run_matrix import ROOT, OUT, COMPILER, dump, sha, environment, parameters


def extract(source, signature):
    # Ignore braces inside comments/strings when locating the body; preserve
    # the original bytes in the exported method.
    clean = re.sub(r'//[^\n]*|/\*[\s\S]*?\*/|"(?:\\.|[^"\\])*"',
                   lambda m: ' '*len(m[0]), source)
    start = clean.index(signature)
    begin = clean.index('{', start)
    depth = 1; end = begin+1
    while depth:
        if clean[end] == '{': depth += 1
        if clean[end] == '}': depth -= 1
        end += 1
    return source[start:end]


def compare_case(ref, case, skip_vtu=False):
    required = ['regression_state.bin']
    required += ['dat/'+p.name for p in (ref/'dat').glob('*.dat')]
    required += ['kanaya_diagnostic/'+name for name in ['modal_native.bin', 'modal_energy_summary.csv',
        'flow_geometry.csv', 'force_regions.csv', 'contact_regions.csv', 'consistency.csv']]
    required += ['wav/test_sound.wav']
    if not skip_vtu:
        required += ['result/'+p.name for p in (ref/'result').glob('*.vtu')]
    differences = []
    for name in required:
        if sha(ref/name) != sha(case/name): differences.append(name)
    return {'passed': not differences, 'bitwise_identical_files': len(required)-len(differences),
            'different': differences}


def modern():
    ref = OUT/'validation/untouched_80/output'
    results = {}
    for case in ['modern_implicit_80', 'modern_explicit_80']:
        results[case] = compare_case(ref, OUT/'validation'/case/'output')
        assert results[case]['passed'], results
    dump(OUT/'validation/modern_regression.json', results)
    print('PASS untouched / implicit modern / explicit modern are bitwise identical', results)


def open_modern():
    ref=OUT/'validation/untouched_open_80/output'
    results={}
    for case in ['modern_open_final_80','modern_open_no_vtu_80']:
        results[case]=compare_case(ref,OUT/'validation'/case/'output',skip_vtu='no_vtu' in case)
        assert results[case]['passed'], results
        flow=pd.read_csv(OUT/'validation'/case/'output/kanaya_diagnostic/flow_geometry.csv')
        assert flow.Ug_m3_s.abs().max()>0, 'open-flow regression did not exercise flow'
    dump(OUT/'validation/modern_open_regression.json',results)
    print('PASS open-flow current final binary and VTU suppression are bitwise identical',results)


def parsers():
    directory = OUT/'validation/parser_final'; directory.mkdir(parents=True)
    # Parser-only binary does not initialize geometry or execute a solver.
    code = '#include "SimulationParams.h"\nint main(int c,char**v){SimulationParams p;std::string e;if(c!=2)return 2;if(!p.loadFromFile(v[1],e)||!p.validate(e)){std::cerr<<e;return 1;}return 0;}\n'
    (directory/'parser.cpp').write_text(code)
    binary = directory/'parser'
    subprocess.run([str(COMPILER/'bin/icpx'), '-O3', '-std=c++17', '-I'+str(ROOT/'include/simulation'),
        '-I'+str(ROOT/'include/fluid'), str(directory/'parser.cpp'), str(ROOT/'src/simulation/readParams.cpp'),
        '-o', str(binary)], env=environment(), check=True)
    examples = [('default', '', True), ('modern', 'glottalMethodProfile=modern', True),
        ('all', 'glottalMethodProfile=legacy_fluid_all', True),
        ('coefficient', 'glottalMethodProfile=custom\nlegacyFlowCoefficients=1', True),
        ('bad_flag', 'glottalMethodProfile=custom\nlegacyArea=2', False),
        ('conflict', 'glottalMethodProfile=modern\nlegacyArea=1', False),
        ('bad_profile', 'glottalMethodProfile=unknown', False),
        ('incompatible', 'glottalMethodProfile=custom\nlegacySurfacePressureLoad=1', False),
        ('contact', 'glottalMethodProfile=custom\nlegacyContact=1', False),
        ('integrator', 'glottalMethodProfile=custom\nlegacyIntegrator=1', False),
        ('tract', 'vocalTractLengthM=0.175', True),
        ('bad_tract', 'vocalTractLengthM=-1', False)]
    results = []
    for name, extra, accepted in examples:
        path = directory/(name+'.txt'); path.write_text(parameters(80, extra=extra))
        r = subprocess.run([str(binary), str(path)], env=environment(), capture_output=True, text=True)
        assert (r.returncode == 0) == accepted, (name, r.stderr)
        results.append({'name': name, 'expected_accept': accepted, 'returncode': r.returncode, 'message': r.stderr})
    dump(directory/'validation.json', {'passed': True, 'cases': results})
    print('PASS parser acceptance/rejection, old positional format and profiles')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=['modern', 'open-modern', 'parser'])
    args = parser.parse_args()
    {'modern': modern, 'open-modern': open_modern, 'parser': parsers}[args.action]()
