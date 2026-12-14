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
    cc.add_argument('--night', nargs='+', help='One or more real observing nights YYYY-MM-DD')
    cc.add_argument('--joint-engine', choices=['reference','numba'])
    cc.add_argument('--joint-threads', type=int)
    cc.add_argument('--grid', choices=['survey','fine','zoom'], default=None)
    cc.add_argument('--joint-kp-center', type=float)
    cc.add_argument('--joint-vsys-center', type=float)
    cc.add_argument('--order-mask', type=Path, help='JSON order exclusion mask')
    cc.add_argument('--refresh-prepared', action='store_true', help='Refit SYSREM even if preparation exists')
    cc.add_argument('--joint-kp-halfwidth', type=float)
    cc.add_argument('--joint-vsys-halfwidth', type=float)
    cc.add_argument('--joint-step', type=float)
    cc.add_argument('--sysrem', type=int, nargs='+', default=[5])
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
    observe = sub.add_parser('observe', help='Observe an existing planetary FITS with constant-S/N orders')
    observe.add_argument('config', type=Path)
    observe.add_argument('--seed', type=int, default=42)
    observe.add_argument('--snr', type=float, default=None,
                         help='Constant S/N for non-VIOLA; VIOLA uses ETC-derived electron noise')
    observe.add_argument('--stellar-npz', type=Path)
    observe.add_argument('--overwrite', action='store_true')
    tellcorr = sub.add_parser('tellcorr', add_help=False, help='Correct real extracted CRIRES+ observations')
    sub.add_parser('read', aliases=['ingest'], add_help=False, help='Read original VIPER extractions without telluric correction')
    sub.add_parser('retrieve', add_help=False, help='Retrieve absolute atmospheric abundances from certified extraction products')
    sub.add_parser('extract', add_help=False, help='Extract shared empirical transmission from observation-only native spectra')
    args, remaining = parser.parse_known_args(argv)
    if args.command in ('read', 'ingest'):
        from .observational_ingest import main as ingest_main
        return ingest_main(remaining)
    if args.command == 'extract':
        from .observational_extract import main as extract_main
        return extract_main(remaining)
    if args.command == 'retrieve':
        from .observational_retrieve import main as retrieve_main
        return retrieve_main(remaining)
    if args.command == 'simulate':
        from .full_crires import main as full_main
        return full_main(remaining)
    if args.command == 'tellcorr':
        from .telluric_correction.command import add_arguments, run
        local = argparse.ArgumentParser(prog='exoatmosim tellcorr')
        add_arguments(local)
        result = run(local.parse_args(remaining))
        print(f'[SUCCESS] tellcorr: {result}')
        return 0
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
    elif args.command == 'combine':
        from .combine import combine_maps
        result = combine_maps(args.planet, instruments=tuple(args.instruments),
                              seeds=tuple(args.seeds), species=tuple(args.species),
                              sysrem=args.sysrem, data_dir=args.data_dir,
                              overwrite=args.overwrite)
    elif args.command == 'cc':
        from .cc import cross_correlate_run
        joint = args.night is not None and len(args.night)>1
        joint_options = (args.grid, args.joint_kp_center, args.joint_vsys_center,
                         args.order_mask, args.joint_engine, args.joint_threads, args.joint_kp_halfwidth,
                         args.joint_vsys_halfwidth, args.joint_step)
        if not joint and (any(x is not None for x in joint_options) or args.refresh_prepared):
            parser.error('Joint grid/mask options require at least two nights')
        if args.refresh_prepared and args.cc_only:
            parser.error('--refresh-prepared and --cc-only are incompatible')
        if any(n<0 for n in args.sysrem) or len(set(args.sysrem))!=len(args.sysrem):
            parser.error('SYSREM iterations must be distinct nonnegative integers')
        for n in args.sysrem:
            if joint:
                from .cc_joint import run_joint
                result = run_joint(args.config, nights=args.night, seed=args.seed,
                        sysrem=n, species=tuple(args.species),
                        prepare_only=args.prepare_only, cc_only=args.cc_only,
                        overwrite=args.overwrite, kp_halfwidth=args.joint_kp_halfwidth,
                        offset_halfwidth=args.joint_vsys_halfwidth, step=args.joint_step,
                        grid=args.grid or 'survey', kp_center=args.joint_kp_center,
                        offset_center=args.joint_vsys_center if args.joint_vsys_center is not None else 0.,
                        order_mask=args.order_mask, refresh_prepared=args.refresh_prepared,
                        engine=args.joint_engine or 'reference', threads=args.joint_threads)
            elif args.night is not None:
                from .cc_real import run_real
                result = run_real(args.config, night=args.night[0], seed=args.seed,
                        sysrem=n, species=tuple(args.species),
                        prepare_only=args.prepare_only, cc_only=args.cc_only,
                        overwrite=args.overwrite)
            else:
                result = cross_correlate_run(args.config, seed=args.seed,
                        sysrem=n, species=tuple(args.species),
                        prepare_only=args.prepare_only, cc_only=args.cc_only,
                        overwrite=args.overwrite)
            print(f'[CC] SYSREM {n}: {result}')
    elif args.command == 'spectrum':
        result = workflow.calculate_spectrum(args.config, backend=args.backend,
                                             seed=args.seed, overwrite=args.overwrite,
                                             create_templates=args.create_templates)
    else:
        result = workflow.simulate_observation(args.config, seed=args.seed,
                snr=args.snr, stellar_npz=args.stellar_npz, overwrite=args.overwrite)
    print(f'[SUCCESS] {args.command}: {result}')
    return 0


if __name__ == '__main__':
    main()
