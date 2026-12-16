"""HMSAO-V2 science pipeline: L1C -> L3 feature brightness (6300, 5577, 7774, 7826).

The counterpart of pipeline.py (L0 -> L2) for the science products. Settings: config_requirements/sci_config.toml.
Stages, switched by [run_flags]:

  RUN_AUX        build (or check) the aux files of [aux.dates]: 6300/5577 day templates, 7774 triplet reference,
                 7826 N2+ band reference (l3_converter/make_aux_<type>.py)
  RUN_L3         L1C -> L3, one file per feature and day (l3_converter/hmsao_l3_converter.py)
  RUN_QUICKLOOK  keograms and example fits (l3_converter/quicklook_l3.py)

Unlike pipeline.py, nothing runs on import: run it as a script.

  python sci_pipeline.py
  python sci_pipeline.py --config path/to/other_sci_config.toml
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tomllib
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent
DEFAULT_CONFIG = ROOT / 'config_requirements' / 'sci_config.toml'


def str_to_bool(val) -> bool:
    if isinstance(val, bool):
        return val
    val = str(val).strip().lower()
    if val in ('true', 't', 'yes', 'y', '1'):
        return True
    if val in ('false', 'f', 'no', 'n', '0'):
        return False
    raise ValueError(f'Invalid boolean string: {val!r}')


def load_config(path: str | Path = DEFAULT_CONFIG) -> dict:
    """Read the TOML file and replace every '**' value with the same key from [common]."""
    with open(path, 'rb') as f:
        config = tomllib.load(f)
    common = config.get('common', {})

    def fill(d: dict, where: str) -> None:
        for k, v in d.items():
            if isinstance(v, dict):
                fill(v, f'{where}.{k}')
            elif v == '**':
                if k not in common:
                    raise KeyError(f"[{where}] {k} = '**' but [common] has no {k}")
                d[k] = common[k]
    for key, table in config.items():
        if key != 'common' and isinstance(table, dict):
            fill(table, key)
    return config


def path(p: str) -> Path:
    """~ expanded; relative paths are relative to this repository."""
    q = Path(p).expanduser()
    return q if q.is_absolute() else ROOT / q


def as_list(v) -> list[str]:
    return [str(x) for x in v] if isinstance(v, (list, tuple)) else [s for s in str(v).split(',') if s]


def feature_options(table: dict) -> dict:
    """[l3_converter.feature_options."<feature>"] tables -> {feature: Options kwargs}; TOML lists -> tuples
    (the Options ranges are tuples)."""
    return {feat: {k: tuple(v) if isinstance(v, list) else v for k, v in opts.items()}
            for feat, opts in table.items()}


def run_aux(config: dict) -> None:
    from l3_converter.hmsao_l3_converter import FEATURES, L3Config, find_aux
    sub = config['aux']
    dates = {str(k): str(v) for k, v in sub['dates'].items()}
    feats = as_list(config['l3_converter']['features'])
    cfg = L3Config(rootdir=path(sub['l1c_dir']), destdir='', dest_prefix='', overwrite=False, features=feats,
                   dates=None, obs_location=tuple(sub['obs_location']), template_dir=path(sub['template_dir']),
                   aux_dates=dates, rebuild_aux=str_to_bool(sub['rebuild']), aux_zabinsize=float(sub['zabinsize']))
    # 7774 first: the 7826 band reference takes its line shape from the 7774 reference of the same date
    for n in sorted(feats, key=lambda n: n != '7774'):
        if n not in FEATURES:
            raise ValueError(f'unknown feature {n}; known: {list(FEATURES)}')
        if n not in dates:
            print(f'  {n}: no date in [aux.dates]; the L3 step will use the single aux file in the template dir')
            continue
        fn = find_aux(FEATURES[n], cfg)
        print(f'  {n}: {fn.name}')


def run_l3(config: dict) -> None:
    from l3_converter.hmsao_l3_converter import L3Config, main as l3_main
    sub = config['l3_converter']
    aux = config['aux']
    l3_main(L3Config(
        rootdir=path(sub['l1c_dir']),
        destdir=path(sub['l3_dir']),
        dest_prefix=sub['dest_prefix'],
        overwrite=str_to_bool(sub['overwrite']),
        features=as_list(sub['features']),
        dates=as_list(sub['dates']),
        obs_location=tuple(float(x) for x in sub['obs_location']),
        template_dir=path(sub['template_dir']),
        aux_dates={str(k): str(v) for k, v in aux['dates'].items()},
        rebuild_aux=False,                      # RUN_AUX does the rebuilding
        aux_zabinsize=float(aux['zabinsize']),
        sza_cut=float(sub['sza_cut']),
        night_sza=float(sub['night_sza']),
        min_exposure=float(sub['min_exposure']),
        save_spectra=str_to_bool(sub['save_spectra']),
        workers=int(sub['workers']),
        progress=str_to_bool(sub['progress']),
        feature_options=feature_options(sub.get('feature_options', {})),
    ))


def run_quicklook(config: dict) -> None:
    sub = config['quicklook']
    prefix = config['l3_converter']['dest_prefix']
    prefix = prefix if 'l3' in prefix.lower() else prefix + '_l3'
    l3dir = path(sub['l3_dir'])
    script = ROOT / 'l3_converter' / 'quicklook_l3.py'
    for date in as_list(sub['dates']):
        for feat in as_list(sub['features']):
            fn = l3dir / date[:6] / f'{prefix}_{date}_{feat}.nc'
            if not fn.exists():
                print(f'  {fn.name} not found, skipping')
                continue
            cmd = [sys.executable, str(script), date, feat, '--l3dir', str(l3dir), '--l1cdir', str(path(sub['l1c_dir'])),
                   '--prefix', prefix, '--location', *[str(x) for x in sub['obs_location']], '--za', str(sub['za']),
                   '--sza', str(sub['sza']), '--snr', str(sub['snr']),
                   '--template-dir', str(path(config['aux']['template_dir']))]
            if not str_to_bool(sub['fits']):
                cmd.append('--no-fits')
            if subprocess.run(cmd).returncode != 0:      # a plot problem does not stop the pipeline
                print(f'  quick-look of {date} {feat} FAILED (see the traceback above); continuing')


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description='HMSAO-V2 science pipeline (L1C -> L3).')
    p.add_argument('--config', default=str(DEFAULT_CONFIG), help='sci_config.toml to use')
    a = p.parse_args(argv)
    config = load_config(a.config)
    flags = {k: str_to_bool(v) for k, v in config['run_flags'].items()}
    print(f'config: {a.config}')
    stages = [('RUN_AUX', 'aux files', run_aux), ('RUN_L3', 'L1C -> L3', run_l3),
              ('RUN_QUICKLOOK', 'quick-look plots', run_quicklook)]
    for flag, name, fn in stages:
        if flags.get(flag, False):
            print(f'Running {name} ########################################', flush=True)
            t0 = perf_counter()
            fn(config)
            print(f'{name} done [{perf_counter() - t0:.0f} s]', flush=True)


if __name__ == '__main__':
    main()
