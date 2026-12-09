"""Command-line stages for ExoAtmoSim. See `exoatmosim <stage> --help`."""
from __future__ import annotations
import argparse
from pathlib import Path


def main(argv=None):
    parser = argparse.ArgumentParser(prog='exoatmosim',
                        description='Atmosphere, transmission spectrum and instrument observation simulation')
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('simulate', add_help=False, help='Run the complete NASA → FastChem → POSEIDON → instrument workflow')
    config = sub.add_parser('config', help='Create or reuse a NASA planet configuration')
    config.add_argument('--planet', required=True)
    config.add_argument('--instrument', default='CRIRES_K')
    config.add_argument('--data-dir', type=Path, default=Path('data'))
    config.add_argument('--site-config', type=Path)
    config.add_argument('--refresh-config', action='store_true')
    config.add_argument('--fresh', action='store_true')
    atmosphere = sub.add_parser('atmosphere', help='Compute atmospheric T-P and abundance diagnostics')
    atmosphere.add_argument('config', type=Path)
    atmosphere.add_argument('--seed', type=int, default=42)
    atmosphere.add_argument('--overwrite', action='store_true')
    template = sub.add_parser('template', help='Compute a single-species cross-correlation transmission template')
    template.add_argument('config', type=Path)
    template.add_argument('--species', required=True, help='Species name as used in atmospheric abundances (e.g. O3)')
    template.add_argument('--seed', type=int, default=42)
    template.add_argument('--overwrite', action='store_true')
    spectrum = sub.add_parser('spectrum', help='Compute a planetary transmission spectrum')
    spectrum.add_argument('config', type=Path)
    spectrum.add_argument('--backend', default='poseidon', choices=['poseidon'])
    spectrum.add_argument('--seed', type=int, default=42)
    spectrum.add_argument('--overwrite', action='store_true')
    spectrum.add_argument('--create-templates', action='store_true',
                          help='Generate all non-bulk species templates in the same POSEIDON run')
    cc = sub.add_parser('cc', help='Prepare and cross-correlate existing observed spectra')
    cc.add_argument('config', type=Path)
    cc.add_argument('--seed', type=int, default=42)
    cc.add_argument('--sysrem', type=int, default=5)
    cc.add_argument('--species', nargs='+', required=True,
                    help='Existing species templates, e.g. O2 O3 H2O')
    cc_mode = cc.add_mutually_exclusive_group()
    cc_mode.add_argument('--prepare-only', action='store_true')
    cc_mode.add_argument('--cc-only', action='store_true')
    cc.add_argument('--overwrite', action='store_true')
    combine = sub.add_parser('combine', help='Combine Kp-Vsys CCF maps across instruments and seeds')
    combine.add_argument('--planet', required=True)
    combine.add_argument('--instruments', nargs='+', required=True)
    combine.add_argument('--seeds', nargs='+', type=int, required=True)
    combine.add_argument('--species', nargs='+', default=['O2', 'O3', 'H2O'])
    combine.add_argument('--sysrem', type=int, default=5)
    combine.add_argument('--data-dir', type=Path, default=Path('data'))
    combine.add_argument('--overwrite', action='store_true')
    tms = sub.add_parser('tms', help='Recover and stack direct transmission spectra')
    tms.add_argument('config', type=Path)
    tms.add_argument('--wl-range', nargs=2, type=float, required=True, metavar=('MIN_NM', 'MAX_NM'))
    tms_seeds = tms.add_mutually_exclusive_group()
    tms_seeds.add_argument('--seed', type=int, default=0)
    tms_seeds.add_argument('--seeds', nargs='+', type=int)
    tms.add_argument('--zoom', nargs=2, type=float, metavar=('MIN_NM','MAX_NM'),
                     help='Zoom bounds in selected display wavelength medium')
    tms.add_argument('--bin-pixels', type=int, default=1,
                     help='Native pixels per non-overlapping display bin')
    tms.add_argument('--wavelength-medium', choices=['air','vacuum'], default='vacuum',
                     help='Wavelength convention for new plots; --wl-range remains air nm')
    tms.add_argument('--overwrite', action='store_true')
    observe = sub.add_parser('observe', help='Observe an existing planetary FITS with constant-S/N orders')
    observe.add_argument('config', type=Path)
    observe.add_argument('--seed', type=int, default=42)
    observe.add_argument('--snr', type=float, default=None,
                         help='Constant S/N for non-VIOLA; VIOLA uses ETC-derived electron noise')
    observe.add_argument('--stellar-npz', type=Path)
    observe.add_argument('--master-library', type=Path, help='Vacuum optical-depth master (CRIRES_K only)')
    observe.add_argument('--overwrite', action='store_true')
    args, remaining = parser.parse_known_args(argv)
    if args.command == 'simulate':
        from .full_crires import main as full_main
        return full_main(remaining)
    if remaining:
        parser.error('unrecognized arguments: ' + ' '.join(remaining))
    from . import workflow
    if args.command == 'config':
        result = workflow.make_config(args.planet, instrument=args.instrument,
                data_dir=args.data_dir, site_config=args.site_config,
                refresh=args.refresh_config, fresh=args.fresh)
    elif args.command == 'atmosphere':
        result = workflow.calculate_atmosphere(args.config, seed=args.seed, overwrite=args.overwrite)
    elif args.command == 'template':
        result = workflow.calculate_template(args.config, species=args.species,
                                             seed=args.seed, overwrite=args.overwrite)
    elif args.command == 'tms':
        from .tms import transmission_spectrum
        result = transmission_spectrum(args.config, seeds=tuple(args.seeds or [args.seed]),
                                       wl_range=args.wl_range, overwrite=args.overwrite,
                                       zoom=args.zoom, bin_pixels=args.bin_pixels,
                                       wavelength_medium=args.wavelength_medium)
    elif args.command == 'combine':
        from .combine import combine_maps
        result = combine_maps(args.planet, instruments=tuple(args.instruments),
                              seeds=tuple(args.seeds), species=tuple(args.species),
                              sysrem=args.sysrem, data_dir=args.data_dir,
                              overwrite=args.overwrite)
    elif args.command == 'cc':
        from .cc import cross_correlate_run
        result = cross_correlate_run(args.config, seed=args.seed,
                sysrem=args.sysrem, species=tuple(args.species),
                prepare_only=args.prepare_only, cc_only=args.cc_only,
                overwrite=args.overwrite)
    elif args.command == 'spectrum':
        result = workflow.calculate_spectrum(args.config, backend=args.backend,
                                             seed=args.seed, overwrite=args.overwrite,
                                             create_templates=args.create_templates)
    else:
        result = workflow.simulate_observation(args.config, seed=args.seed,
                snr=args.snr, stellar_npz=args.stellar_npz, overwrite=args.overwrite, master_library=args.master_library)
    print(f'[SUCCESS] {args.command}: {result}')
    return 0


if __name__ == '__main__':
    main()
