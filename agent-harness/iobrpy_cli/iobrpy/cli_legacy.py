"""Legacy Click command groups and registration.

Runtime hooks stay on the original module to preserve its public integration API.
"""

import platform
import sys
from pathlib import Path
from typing import Optional, List, Dict, Any, Sequence, Tuple

from . import iobrpy_cli as _host


@_host.cli.group()
def analyze():
    """Run TME analysis workflows."""
    pass

@analyze.command('tme-profile')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output directory')
@_host.click.option('--threads', '-t', default=1, help='Thread count')
@_host.click.option('--signatures', default='all', help='Signature groups')
@_host.click.option('--methods', help='Deconvolution methods (comma-separated)')
@_host.click.option('--no-lr', is_flag=True, help='Skip ligand-receptor analysis')
@_host.click.option('--project', '-p', help='Project name to save results')
@_host.click.option('--root', '-r', default='.', type=_host.click.Path(), help='Project root directory')
def tme_profile(input_matrix: str, output: str, threads: int,
                signatures: str, methods: str, no_lr: bool,
                project: str, root: str):
    """Run complete TME profile analysis."""
    analyzer = _host.TMEAnalyzer()

    # Handle output directory
    if project:
        manager = _host.ProjectManager(Path(root))
        try:
            proj = manager.get_project(project)
            output = str(proj.get_output_dir() / 'tme_profile')
        except FileNotFoundError:
            _host.print_json(_host.error_response(f"Project '{project}' not found"))
            sys.exit(1)
    elif not output:
        output = Path(input_matrix).parent / 'tme_profile_output'

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)

    # Parse methods
    deconv_methods = None
    if methods:
        try:
            deconv_methods = [
                _host.TMEAnalyzer.parse_deconvolution_method(method_name)
                for method_name in methods.split(',')
                if method_name.strip()
            ]
        except ValueError as exc:
            _host.print_json(_host.error_response(str(exc)))
            sys.exit(1)

    # Run analysis
    _host.click.echo(f"Running TME profile analysis...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Threads: {threads}")
    _host.click.echo(f"  Signatures: {signatures}")
    _host.click.echo()

    results = analyzer.run_tme_profile(
        input_matrix=Path(input_matrix),
        output_dir=output,
        threads=threads,
        signature_groups=signatures,
        deconvolution_methods=deconv_methods,
        include_lr=not no_lr,
    )

    # Format results
    result_data = {
        'output_dir': str(output),
        'signatures': {
            'success': results['signatures'].success,
            'output': str(results['signatures'].output_file) if results['signatures'].output_file else None,
        },
        'deconvolution': {
            method: {
                'success': r.success,
                'output': str(r.output_file) if r.output_file else None,
                'message': r.message,
            }
            for method, r in results['deconvolution'].items()
        },
        'lr': {
            'success': results['lr'].success if results['lr'] else False,
            'output': str(results['lr'].output_file) if results['lr'] and results['lr'].output_file else None,
        } if results['lr'] else None,
    }

    _host.print_result(result_data, "TME profile analysis completed")

@analyze.command('signature-score')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file')
@_host.click.option('--signatures', default='all', help='Signature groups')
@_host.click.option('--method', type=_host.click.Choice(['pca', 'zscore', 'ssgsea', 'integration']),
              default='integration', help='Scoring method')
@_host.click.option('--threads', '-t', default=1, help='Thread count')
@_host.click.option('--mini-gene-count', default=3, type=int, help='Minimum genes per signature')
@_host.click.option('--adjust-eset', is_flag=True, help='Apply additional filtering before scoring')
def signature_score(input_matrix: str, output: str, signatures: str,
                   method: str, threads: int, mini_gene_count: int, adjust_eset: bool):
    """Calculate signature scores."""
    analyzer = _host.TMEAnalyzer()

    if not output:
        output = Path(input_matrix).parent / 'signature_scores.csv'

    _host.click.echo(f"Calculating signature scores...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Method: {method}")
    _host.click.echo(f"  Signatures: {signatures}")

    # Prepare method-specific parameters
    method_params = {
        'input_matrix': Path(input_matrix),
        'output_file': Path(output),
        'signature_groups': signatures,
        'method': _host.ScoringMethod(method),
        'threads': threads,
        'mini_gene_count': mini_gene_count,
        'adjust_eset': adjust_eset,
    }

    result = analyzer.calculate_signature_scores(**method_params)

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'signature_count': result.signature_count,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@analyze.command('estimate')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file path')
@_host.click.option('--platform', type=_host.click.Choice(['affymetrix', 'agilent', 'illumina']),
              default='affymetrix', help='Platform type for input data')
def estimate_command(input_matrix: str, output: str, platform: str):
    """Calculate ESTIMATE score."""
    from iobrpy.workflow.estimate import main as estimate_main

    # Handle default output
    if not output:
        output = Path(input_matrix).parent / 'estimate_scores.csv'
    else:
        output = Path(output)

    _host.click.echo(f"Calculating ESTIMATE scores...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Platform: {platform}")
    _host.click.echo(f"  Output: {output}")

    # Prepare sys.argv to simulate command line arguments
    original_argv = sys.argv.copy()
    sys.argv = ['iobrpy', '--input', input_matrix, '--output', str(output), '--platform', platform]

    try:
        _host._run_with_stdout_routed(estimate_main)
        result_data = {
            'success': True,
            'input': input_matrix,
            'output': str(output),
            'platform': platform,
            'method': 'ESTIMATE'
        }
        _host.print_result(result_data, "ESTIMATE calculation completed")
    except Exception as e:
        result_data = {
            'success': False,
            'input': input_matrix,
            'output': str(output),
            'platform': platform,
            'method': 'ESTIMATE',
            'error': str(e)
        }
        _host.print_result(result_data, f"ESTIMATE calculation failed: {str(e)}")
    finally:
        sys.argv = original_argv

@analyze.command('ips')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file path')
def ips_command(input_matrix: str, output: str):
    """Calculate Immunophenoscore (IPS)."""
    import os
    import sys

    from iobrpy.workflow.IPS import main as ips_main

    # Handle default output
    if not output:
        output = Path(input_matrix).parent / 'IPS_results.txt'
    else:
        output = Path(output)

    _host.click.echo(f"Calculating Immunophenoscore...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")

    # Prepare sys.argv to simulate command line arguments
    original_argv = sys.argv.copy()
    sys.argv = ['iobrpy', '--input', input_matrix, '--output', str(output)]

    try:
        _host._run_with_stdout_routed(ips_main)
        result_data = {
            'success': True,
            'input': input_matrix,
            'output': str(output),
            'method': 'IPS'
        }
        _host.print_result(result_data, "IPS calculation completed")
    except Exception as e:
        result_data = {
            'success': False,
            'input': input_matrix,
            'output': str(output),
            'method': 'IPS',
            'error': str(e)
        }
        _host.print_result(result_data, f"IPS calculation failed: {str(e)}")
    finally:
        sys.argv = original_argv

@analyze.command('mcpcounter')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file path')
@_host.click.option('--features', required=True,
              type=_host.click.Choice(['affy133P2_probesets', 'HUGO_symbols', 'ENTREZ_ID', 'ENSEMBL_ID']),
              help='Type of gene identifiers')
def mcpcounter_command(input_matrix: str, output: str, features: str):
    """Run MCPcounter estimation."""
    from iobrpy.workflow.mcpcounter import MCPcounter_estimate, preprocess_input
    import pandas as pd

    # Handle default output
    if not output:
        output = Path(input_matrix).parent / 'mcpcounter_results.txt'
    else:
        output = Path(output)

    _host.click.echo(f"Running MCPcounter estimation...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Features: {features}")
    _host.click.echo(f"  Output: {output}")

    # Load and preprocess input
    ext = Path(input_matrix).suffix.lower()
    if ext == '.csv':
        sep = ','
    elif ext in ('.tsv', '.txt'):
        sep = '\t'
    else:
        sep = None

    df = pd.read_csv(input_matrix, sep=sep, index_col=0,
                     engine='python' if sep is None else None)

    # Clean gene names
    df.index = df.index.str.replace(r'\..*', '', regex=True)
    df.index = df.index.str.upper().str.strip()

    if df.index.duplicated().any():
        dup_count = df.index.duplicated(keep=False).sum()
        _host.click.echo(f"Warning: {dup_count} duplicate genes found; keeping max expression per gene.")
        df = df.groupby(df.index).max()

    # Run MCPcounter
    try:
        results = _host._run_with_stdout_routed(MCPcounter_estimate, df, features)
        results.T.to_csv(output, sep='\t', float_format='%.6f')

        result_data = {
            'success': True,
            'input': input_matrix,
            'output': str(output),
            'features': features,
            'method': 'MCPcounter'
        }
        _host.print_result(result_data, "MCPcounter estimation completed")
    except Exception as e:
        result_data = {
            'success': False,
            'input': input_matrix,
            'output': str(output),
            'features': features,
            'method': 'MCPcounter',
            'error': str(e)
        }
        _host.print_result(result_data, f"MCPcounter estimation failed: {str(e)}")

@analyze.command('deconvolute')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output directory')
@_host.click.option('--method', type=_host.click.Choice(['cibersort', 'ips', 'estimate', 'mcpcounter', 'quantiseq', 'epic', 'bayesprism'], case_sensitive=False),
              required=True, help='Deconvolution method')
@_host.click.option('--threads', '-t', default=1, help='Thread count')
@_host.click.option('--cibersort-perm', type=int, help='Number of permutations for CIBERSORT')
@_host.click.option('--cibersort-qn/--no-cibersort-qn', default=False, help='Quantile normalization for CIBERSORT')
@_host.click.option('--cibersort-absolute/--no-cibersort-absolute', default=False, help='Run CIBERSORT in absolute mode')
@_host.click.option('--cibersort-abs-method', type=_host.click.Choice(['sig.score', 'no.sumto1']), help='Absolute scoring method for CIBERSORT')
@_host.click.option('--estimate-platform', type=_host.click.Choice(['affymetrix', 'agilent', 'illumina']), help='Platform for ESTIMATE')
@_host.click.option('--epic-reference', type=_host.click.Choice(['TRef', 'BRef', 'both']), default='TRef', help='Reference for EPIC')
@_host.click.option('--quantiseq-arrays', is_flag=True, help='Apply quantile normalization for array data')
@_host.click.option('--quantiseq-signame', help='Signature name for quanTIseq')
@_host.click.option('--quantiseq-tumor', is_flag=True, help='Calculate tumor score for quanTIseq')
@_host.click.option('--quantiseq-scale-mrna', is_flag=True, help='Scale mRNA for quanTIseq')
@_host.click.option('--quantiseq-method', type=_host.click.Choice(['lsei', 'hampel', 'huber', 'bisquare']), help='Method for quanTIseq')
@_host.click.option('--quantiseq-rmgenes', help='Genes to remove for quanTIseq')
@_host.click.option('--mcpcounter-features', help='Feature columns for MCPcounter')
@_host.click.option('--bayesprism-sc-dat', type=_host.click.Path(exists=True), help='Single-cell data for BayesPrism')
@_host.click.option('--bayesprism-cell-state-labels', type=_host.click.Path(exists=True), help='Cell state labels for BayesPrism')
@_host.click.option('--bayesprism-cell-type-labels', type=_host.click.Path(exists=True), help='Cell type labels for BayesPrism')
@_host.click.option('--bayesprism-key', help='Key for BayesPrism')
def deconvolute(input_matrix: str, output: str, method: str, threads: int,
                cibersort_perm: int, cibersort_qn: bool, cibersort_absolute: bool,
                cibersort_abs_method: str, estimate_platform: str, epic_reference: str,
                quantiseq_arrays: bool, quantiseq_signame: str, quantiseq_tumor: bool,
                quantiseq_scale_mrna: bool, quantiseq_method: str, quantiseq_rmgenes: str,
                mcpcounter_features: str, bayesprism_sc_dat: str, bayesprism_cell_state_labels: str,
                bayesprism_cell_type_labels: str, bayesprism_key: str):
    """Run a deconvolution method with advanced options."""
    analyzer = _host.TMEAnalyzer()

    if not output:
        output = Path(input_matrix).parent / 'deconvolution_results'
    else:
        output = Path(output)

    output.mkdir(parents=True, exist_ok=True)

    _host.click.echo(f"Running {method} deconvolution...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")

    # Prepare method-specific parameters
    method_params = {
        'method': _host.TMEAnalyzer.parse_deconvolution_method(method),
        'input_matrix': Path(input_matrix),
        'output_file': output / f"{method}_results.csv",
        'threads': threads,
    }

    # Add method-specific parameters
    if method == 'cibersort':
        if cibersort_perm:
            method_params['perm'] = cibersort_perm
        method_params['qn'] = cibersort_qn
        method_params['absolute'] = cibersort_absolute
        if cibersort_abs_method:
            method_params['abs_method'] = cibersort_abs_method
    elif method == 'estimate':
        if estimate_platform:
            method_params['platform'] = estimate_platform
    elif method == 'epic':
        method_params['reference'] = epic_reference
    elif method == 'quantiseq':
        if quantiseq_arrays:
            method_params['arrays'] = True
        if quantiseq_signame:
            method_params['signame'] = quantiseq_signame
        if quantiseq_tumor:
            method_params['tumor'] = True
        if quantiseq_scale_mrna:
            method_params['scale_mrna'] = True
        if quantiseq_method:
            method_params['method'] = quantiseq_method
        if quantiseq_rmgenes:
            method_params['rmgenes'] = quantiseq_rmgenes
    elif method == 'mcpcounter':
        if mcpcounter_features:
            method_params['features'] = mcpcounter_features
    elif method == 'bayesprism':
        if bayesprism_sc_dat:
            method_params['sc_dat'] = Path(bayesprism_sc_dat)
        if bayesprism_cell_state_labels:
            method_params['cell_state_labels'] = Path(bayesprism_cell_state_labels)
        if bayesprism_cell_type_labels:
            method_params['cell_type_labels'] = Path(bayesprism_cell_type_labels)
        if bayesprism_key:
            method_params['key'] = bayesprism_key

    result = analyzer.run_deconvolution(**method_params)

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'message': result.message,
        'duration_ms': result.duration_ms,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@analyze.command('lr-analysis')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file')
@_host.click.option('--cancer-type', default='pancan', help='Cancer type')
@_host.click.option('--id-type', default='ensembl', help='Gene ID type')
def lr_analysis(input_matrix: str, output: str, cancer_type: str, id_type: str):
    """Run ligand-receptor analysis."""
    analyzer = _host.TMEAnalyzer()

    if not output:
        output = Path(input_matrix).parent / 'lr_scores.csv'

    _host.click.echo(f"Running ligand-receptor analysis...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Cancer type: {cancer_type}")

    result = analyzer.calculate_lr_scores(
        input_matrix=Path(input_matrix),
        output_file=Path(output),
        cancer_type=cancer_type,
        id_type=id_type,
    )

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'pair_count': result.pair_count,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@analyze.command('combine')
@_host.click.argument('result-dir', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output combined file')
@_host.click.option('--methods', help='Comma-separated deconvolution methods to combine (default: all)')
@_host.click.option('--prefix', default='combined', help='Prefix for output file')
def combine_results(result_dir: str, output: str, methods: str, prefix: str):
    """Combine multiple deconvolution results into a summary."""
    import glob

    _host.click.echo(f"Combining deconvolution results from: {result_dir}")
    _host.click.echo(f"  Methods: {methods if methods else 'all'}")
    _host.click.echo(f"  Prefix: {prefix}")
    _host.click.echo()

    result_path = Path(result_dir)
    if not output:
        output = result_path / f'{prefix}_deconvolution.csv'
    else:
        output = Path(output)

    # Find all deconvolution result files
    method_patterns = [
        '*cibersort_results*.csv',
        '*IPS_results*.csv',
        '*estimate_results*.csv',
        '*mcpcounter_results*.csv',
        '*quantiseq_results*.csv',
        '*epic_results*.csv',
        '*bayesprism_results*.csv',
    ]

    if methods:
        # Filter by specified methods
        method_names = [m.strip().lower() for m in methods.split(',')]
        method_patterns = [p for p in method_patterns
                       if any(m in p.lower() for m in method_names)]

    combined_data = None
    sample_names = None

    # Load all deconvolution results
    for pattern in method_patterns:
        for f in result_path.glob(pattern):
            try:
                import pandas as pd
                df = pd.read_csv(f, index_col=0)
                method_name = f.stem.replace('_results', '').replace('_result', '')

                # Add method prefix to columns
                df.columns = [f'{method_name}_{col}' for col in df.columns]

                if combined_data is not None:
                    # Merge with existing data
                    combined_data = pd.concat([combined_data, df], axis=1)
                else:
                    combined_data = df
                    sample_names = df.index.tolist()

                _host.click.echo(f"  Loaded: {f.name}")
            except Exception as e:
                _host.click.echo(f"  Warning: Failed to load {f.name}: {e}", err=True)

    if combined_data is None or combined_data.empty:
        result_data = {
            'success': False,
            'output': str(output),
            'message': 'No deconvolution results found',
        }
        _host.print_result(result_data, result_data['message'])
        return

    # Write combined output
    try:
        combined_data.to_csv(output)
        result_data = {
            'success': True,
            'output': str(output),
            'methods': sorted({c.split('_')[0] for c in combined_data.columns if '_' in c}),
            'sample_count': len(sample_names) if sample_names else 0,
            'message': f'Combined {len(combined_data.columns)} deconvolution results',
        }
    except Exception as e:
        result_data = {
            'success': False,
            'output': str(output),
            'message': f'Failed to write combined output: {e}',
        }

    # Print summary
    if not _host._json_output and result_data.get('success'):
        _host.click.echo(_host.click.style(f"\nCombined {result_data['methods']} results", fg='green'))
        _host.click.echo(f"  Samples: {result_data['sample_count']}")
        _host.click.echo(f"  Output: {output}")
        if sample_names:
            _host.click.echo(f"\nSamples: {', '.join(sample_names[:10])}")
            if len(sample_names) > 10:
                _host.click.echo(f"  ... and {len(sample_names) - 10} more")

    _host.print_result(result_data, result_data['message'])

@analyze.command('cibersort')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file')
@_host.click.option('--threads', '-t', default=1, help='Thread count')
@_host.click.option('--perm', type=int, help='Number of permutations')
@_host.click.option('--qn/--no-qn', default=False, help='Quantile normalization')
@_host.click.option('--absolute/--no-absolute', default=False, help='Run in absolute mode')
@_host.click.option('--abs-method', type=_host.click.Choice(['sig.score', 'no.sumto1']), help='Absolute scoring method')
def cibersort_cmd(input_matrix: str, output: str, threads: int, perm: int,
                  qn: bool, absolute: bool, abs_method: str):
    """Run CIBERSORT deconvolution (shortcut for 'analyze deconvolute --method cibersort')."""
    analyzer = _host.TMEAnalyzer()

    if not output:
        output = str(Path(input_matrix).parent / 'cibersort_results.csv')

    _host.click.echo(f"Running CIBERSORT deconvolution...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")

    method_params = {
        'method': _host.DeconvolutionMethod.CIBERSORT,
        'input_matrix': Path(input_matrix),
        'output_file': Path(output),
        'threads': threads,
        'qn': qn,
        'absolute': absolute,
    }

    if perm:
        method_params['perm'] = perm
    if abs_method:
        method_params['abs_method'] = abs_method

    result = analyzer.run_deconvolution(**method_params)

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@analyze.command('quantiseq')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file')
@_host.click.option('--threads', '-t', default=1, help='Thread count')
@_host.click.option('--arrays', is_flag=True, help='Apply array-mode normalization')
@_host.click.option('--signame', help='Signature name')
@_host.click.option('--tumor', is_flag=True, help='Calculate tumor score')
@_host.click.option('--scale-mrna', is_flag=True, help='Scale mRNA')
@_host.click.option('--method', type=_host.click.Choice(['lsei', 'hampel', 'huber', 'bisquare']), help='Deconvolution method')
@_host.click.option('--rmgenes', help='Genes to remove')
def quantiseq_cmd(input_matrix: str, output: str, threads: int,
                 arrays: bool, signame: str, tumor: bool,
                 scale_mrna: bool, method: str, rmgenes: str):
    """Run quanTIseq deconvolution (shortcut for 'analyze deconvolute --method quantiseq')."""
    analyzer = _host.TMEAnalyzer()

    if not output:
        output = str(Path(input_matrix).parent / 'quantiseq_results.csv')

    _host.click.echo(f"Running quanTIseq deconvolution...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")

    method_params = {
        'method': _host.DeconvolutionMethod.QUANTISEQ,
        'input_matrix': Path(input_matrix),
        'output_file': Path(output),
        'threads': threads,
    }

    if arrays:
        method_params['arrays'] = True
    if signame:
        method_params['signame'] = signame
    if tumor:
        method_params['tumor'] = True
    if scale_mrna:
        method_params['scale_mrna'] = True
    if method:
        method_params['method'] = method
    if rmgenes:
        method_params['rmgenes'] = rmgenes

    result = analyzer.run_deconvolution(**method_params)

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@analyze.command('epic')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output file')
@_host.click.option('--threads', '-t', default=1, help='Thread count')
@_host.click.option('--reference', type=_host.click.Choice(['TRef', 'BRef', 'both']), default='TRef',
              help='Reference profile')
def epic_cmd(input_matrix: str, output: str, threads: int, reference: str):
    """Run EPIC deconvolution (shortcut for 'analyze deconvolute --method epic')."""
    analyzer = _host.TMEAnalyzer()

    if not output:
        output = str(Path(input_matrix).parent / 'epic_results.csv')

    _host.click.echo(f"Running EPIC deconvolution...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Reference: {reference}")

    method_params = {
        'method': _host.DeconvolutionMethod.EPIC,
        'input_matrix': Path(input_matrix),
        'output_file': Path(output),
        'threads': threads,
        'reference': reference,
    }

    result = analyzer.run_deconvolution(**method_params)

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@analyze.command('bayesprism')
@_host.click.argument('input-matrix', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--threads', '-t', default=8, help='Number of CPU cores')
@_host.click.option('--sc-dat', type=_host.click.Path(), help='Custom single-cell count matrix (genes x cells)')
@_host.click.option('--cell-state-labels', type=_host.click.Path(), help='Custom cell state labels file')
@_host.click.option('--cell-type-labels', type=_host.click.Path(), help='Custom cell type labels file')
@_host.click.option('--key', help='Tumor key for custom reference (default: Malignant_cells)')
def bayesprism_cmd(input_matrix: str, output: str, threads: int,
                  sc_dat: str, cell_state_labels: str, cell_type_labels: str, key: str):
    """Run BayesPrism deconvolution (Bayesian with uncertainty estimates)."""
    analyzer = _host.TMEAnalyzer()

    _host.click.echo(f"Running BayesPrism deconvolution...")
    _host.click.echo(f"  Input: {input_matrix}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Threads: {threads}")

    method_params = {
        'method': _host.DeconvolutionMethod.BAYESPRISM,
        'input_matrix': Path(input_matrix),
        'output_file': Path(output),
        'threads': threads,
    }

    if sc_dat:
        method_params['sc_dat'] = Path(sc_dat)
    if cell_state_labels:
        method_params['cell_state_labels'] = Path(cell_state_labels)
    if cell_type_labels:
        method_params['cell_type_labels'] = Path(cell_type_labels)
    if key:
        method_params['key'] = key

    result = analyzer.run_deconvolution(**method_params)

    result_data = {
        'success': result.success,
        'output': str(result.output_file) if result.output_file else None,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@_host.cli.group()
def immune():
    """Run immune repertoire analysis (HLA typing, TCR/BCR reconstruction)."""
    pass

@immune.command('trust4')
@_host.click.option('--bam', '-b', type=_host.click.Path(exists=True), help='Single BAM file')
@_host.click.option('--bam-dir', type=_host.click.Path(exists=True), help='Directory with BAM files')
@_host.click.option('--fastq-dir', type=_host.click.Path(exists=True), help='Directory with FASTQ files')
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--threads', '-t', default=8, help='Number of threads')
@_host.click.option('--batch', is_flag=True, help='Batch mode (process multiple samples)')
def trust4_cmd(bam: str, bam_dir: str, fastq_dir: str,
              output: str, threads: int, batch: bool):
    """Run TRUST4 TCR/BCR repertoire reconstruction."""
    from .core.hla_tcr import HLATCRAnalyzer, Trust4Mode

    analyzer = HLATCRAnalyzer()

    mode = Trust4Mode.BATCH if (batch or bam_dir or fastq_dir) else Trust4Mode.SINGLE

    # Validate input
    if not bam and not bam_dir and not fastq_dir:
        _host.click.echo("Error: Must specify --bam, --bam-dir, or --fastq-dir")
        sys.exit(1)

    _host.click.echo(f"Running TRUST4...")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Mode: {mode.value}")
    _host.click.echo(f"  Threads: {threads}")

    result = analyzer.run_trust4(
        bam_file=Path(bam) if bam else None,
        bam_dir=Path(bam_dir) if bam_dir else None,
        fastq_dir=Path(fastq_dir) if fastq_dir else None,
        output_dir=Path(output),
        mode=mode,
        threads=threads,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'immune_data_file': str(result.immune_data_file) if result.immune_data_file else None,
        'indices_file': str(result.indices_file) if result.indices_file else None,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@immune.command('spechla')
@_host.click.option('--sample-name', '-n', required=True, help='Sample name')
@_host.click.option('--read1', '-1', type=_host.click.Path(exists=True), required=True,
              help='Read1 FASTQ.gz')
@_host.click.option('--read2', '-2', type=_host.click.Path(exists=True), required=True,
              help='Read2 FASTQ.gz')
@_host.click.option('--use-exon', '-u', type=_host.click.Choice(['0', '1']), default='1',
              help='SpecHLA pipeline type (1=exon/RNA, 0=WGS)')
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--threads', '-t', default=8, help='Number of threads')
def spechla_cmd(sample_name: str, read1: str, read2: str,
                use_exon: str, output: str, threads: int):
    """Run SpecHLA RNA-seq exon-level HLA typing."""
    from .core.hla_tcr import HLATCRAnalyzer

    analyzer = HLATCRAnalyzer()

    _host.click.echo(f"Running SpecHLA HLA typing...")
    _host.click.echo(f"  Sample: {sample_name}")
    _host.click.echo(f"  Read1: {read1}")
    _host.click.echo(f"  Read2: {read2}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Use exon: {use_exon}")
    _host.click.echo(f"  Threads: {threads}")

    result = analyzer.run_spechla(
        sample_name=sample_name,
        read1=Path(read1),
        read2=Path(read2),
        output_dir=Path(output),
        threads=threads,
        use_exon=int(use_exon),
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@immune.command('extract-hla-read')
@_host.click.option('--sample', '-s', required=True, help='Sample name (e.g., NA12878)')
@_host.click.option('--bam', '-b', type=_host.click.Path(exists=True), required=True,
              help='Sorted and indexed BAM or CRAM file')
@_host.click.option('--ref', '-r', type=_host.click.Choice(['hg38', 'hg19']), required=True,
              help='Reference genome (hg38 or hg19)')
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--no-auto-install', is_flag=True,
              help='Disable automatic installation of missing tools')
def extract_hla_read_cmd(sample: str, bam: str, ref: str,
                        output: str, no_auto_install: bool):
    """Extract HLA-related reads from BAM/CRAM files for HLA typing.

    This command extracts HLA-related reads from BAM/CRAM files and converts
    them to FASTQ format, which is a prerequisite for SpecHLA HLA typing.

    Required dependencies: samtools, bamutil, libdeflate=1.25, htslib=1.21
    These will be auto-installed via conda/mamba if not present.
    """
    from .core.hla_tcr import HLATCRAnalyzer

    analyzer = HLATCRAnalyzer()

    _host.click.echo(f"Extracting HLA reads from BAM file...")
    _host.click.echo(f"  Sample: {sample}")
    _host.click.echo(f"  BAM: {bam}")
    _host.click.echo(f"  Reference: {ref}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Auto-install: {not no_auto_install}")
    _host.click.echo()

    result = analyzer.run_extract_hla_read(
        sample_id=sample,
        bam_path=Path(bam),
        ref=ref,
        outdir=Path(output),
        no_auto_install=no_auto_install,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_id': result.sample_id,
        'message': result.message,
        'duration_ms': result.duration_ms,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@immune.command('hla-typing')
@_host.click.option('--bam-dir', '-b', type=_host.click.Path(exists=True), required=True,
              help='Directory containing BAM files')
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--reference', '-r', type=_host.click.Choice(['hg19', 'hg38']), default='hg38',
              help='Reference genome')
@_host.click.option('--threads', '-t', default=8, help='Number of threads')
@_host.click.option('--wgs', is_flag=True, help='Use WGS mode (default: RNA-seq)')
def hla_typing_cmd(bam_dir: str, output: str, reference: str,
                   threads: int, wgs: bool):
    """Run batch HLA typing workflow (extract + SpecHLA)."""
    from .core.hla_tcr import HLATCRAnalyzer

    analyzer = HLATCRAnalyzer()

    _host.click.echo(f"Running HLA typing...")
    _host.click.echo(f"  BAM directory: {bam_dir}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Reference: {reference}")
    _host.click.echo(f"  Threads: {threads}")
    _host.click.echo(f"  WGS mode: {wgs}")

    result = analyzer.run_hla_typing(
        bam_dir=Path(bam_dir),
        output_dir=Path(output),
        reference=reference,
        threads=threads,
        use_wgs=wgs,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'hla_result_file': str(result.hla_result_file) if result.hla_result_file else None,
        'message': result.message,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@_host.cli.group()
def quantify():
    """Run quantification workflows."""
    pass

@quantify.command('qc')
@_host.click.argument('fastq-dir', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), help='Output directory')
@_host.click.option('--threads', '-t', default=8, help='Thread count')
@_host.click.option('--suffix', default='_R1', help='FASTQ suffix pattern')
@_host.click.option('--single-end', is_flag=True, help='Single-end reads')
@_host.click.option('--min-length', default=50, help='Minimum read length')
def fastq_qc(fastq_dir: str, output: str, threads: int, suffix: str,
              single_end: bool, min_length: int):
    """Run FASTQ quality control."""
    workflow = _host.QuantificationWorkflow()

    if not output:
        output = Path(fastq_dir).parent / 'fastq_qc_output'

    _host.click.echo(f"Running FASTQ QC...")
    _host.click.echo(f"  Input: {fastq_dir}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Threads: {threads}")

    result = workflow.run_fastq_qc(
        fastq_dir=Path(fastq_dir),
        output_dir=Path(output),
        threads=threads,
        suffix1=suffix,
        single_end=single_end,
        length_required=min_length,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'message': result.message,
        'duration_ms': result.duration_ms,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@quantify.command('runall')
@_host.click.argument('fastq-dir', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--mode', type=_host.click.Choice(['salmon', 'star']), default='salmon', help='Quantification mode')
@_host.click.option('--index', type=_host.click.Path(), required=True, help='Path to Salmon/STAR index')
@_host.click.option('--threads', '-t', default=8, help='Thread count')
@_host.click.option('--batch-size', default=1, help='Batch size for parallel processing')
@_host.click.option('--suffix', default='_R1', help='FASTQ suffix pattern')
@_host.click.option('--min-length', default=50, help='Minimum read length')
@_host.click.option('--return-feature', default='symbol', help='Gene feature type (ENST, ENSG, symbol)')
@_host.click.option('--idtype', default='ensembl', help='Gene ID type for count2tpm')
@_host.click.option('--org', default='hsa', help='Organism (hsa or mmus)')
@_host.click.option('--deconvolution-methods', help='Comma-separated deconvolution methods')
@_host.click.option('--no-lr', is_flag=True, help='Skip ligand-receptor analysis')
@_host.click.option('--signatures', default='all', help='Signature groups')
@_host.click.option('--run-trust4', is_flag=True, help='Run TRUST4 TCR/BCR analysis')
@_host.click.option('--resume', is_flag=True, help='Resume from existing outputs')
@_host.click.option('--dry-run', is_flag=True, help='Print commands without executing')
@_host.click.option('--lr-cancer-type', default='pancan', help='Cancer type for LR analysis')
def runall_cmd(fastq_dir: str, output: str, mode: str, index: str,
                threads: int, batch_size: int, suffix: str,
                min_length: int, return_feature: str, idtype: str,
                org: str, deconvolution_methods: str, no_lr: bool,
                signatures: str, run_trust4: bool, resume: bool,
                dry_run: bool, lr_cancer_type: str):
    """Run complete end-to-end pipeline from FASTQ to TME results."""
    workflow = _host.QuantificationWorkflow()

    # Parse deconvolution methods
    deconv_methods = None
    if deconvolution_methods:
        try:
            deconv_methods = [
                _host.TMEAnalyzer.parse_deconvolution_method(method_name).value
                for method_name in deconvolution_methods.split(',')
                if method_name.strip()
            ]
        except ValueError as exc:
            _host.print_json(_host.error_response(str(exc)))
            sys.exit(1)

    _host.click.echo(f"Running complete pipeline...")
    _host.click.echo(f"  Mode: {mode}")
    _host.click.echo(f"  FASTQ input: {fastq_dir}")
    _host.click.echo(f"  Index: {index}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Threads: {threads}")
    _host.click.echo(f"  Resume: {resume}")
    _host.click.echo()

    results = workflow.runall(
        fastq_dir=Path(fastq_dir),
        output_dir=Path(output),
        mode=_host.QuantificationMode(mode),
        index=Path(index),
        threads=threads,
        batch_size=batch_size,
        suffix1=suffix,
        length_required=min_length,
        return_feature=return_feature,
        idtype=idtype,
        org=org,
        deconvolution_methods=deconv_methods,
        include_lr=not no_lr,
        signature_groups=signatures,
        run_trust4=run_trust4,
        resume=resume,
        dry_run=dry_run,
        lr_cancer_type=lr_cancer_type,
    )

    # Format results
    result_data = {
        'output_dir': str(output),
        'steps': results['steps'],
        'final': results['final'],
    }

    # Print step-by-step summary
    if not _host._json_output:
        _host.click.echo()
        _host.click.echo(_host.click.style("Pipeline Steps Summary:", fg='blue', bold=True))
        for step, result in results['steps'].items():
            status_icon = "OK" if result.get('success') else "FAIL"
            _host.click.echo(f"  {status_icon} {step:15}: {result.get('message', '')}")
        _host.click.echo()
        _host.click.echo(_host.click.style(results['final']['message'], fg='green' if results['final']['success'] else 'red'))

    _host.print_result(result_data, results['final']['message'])

@quantify.command('clean')
@_host.click.argument('output-dir', type=_host.click.Path())
@_host.click.option('--keep-intermediates', is_flag=True, help='Keep intermediate files, only clean failed run artifacts')
@_host.click.option('--dry-run', is_flag=True, help='Show what would be removed without deleting')
def quantify_clean(output_dir: str, keep_intermediates: bool, dry_run: bool):
    """Clean up intermediate files from pipeline run."""
    from .core import QuantificationWorkflow

    workflow = QuantificationWorkflow()

    _host.click.echo(f"Cleaning pipeline output: {output_dir}")
    _host.click.echo(f"  Keep intermediates: {keep_intermediates}")
    _host.click.echo(f"  Dry run: {dry_run}")
    _host.click.echo()

    result = workflow.clean_pipeline(
        output_dir=Path(output_dir),
        keep_intermediates=keep_intermediates,
        dry_run=dry_run,
    )

    result_data = {
        'success': result.success,
        'files_removed': result.files_removed,
        'dirs_removed': result.dirs_removed,
        'space_freed_mb': result.space_freed_mb,
        'message': result.message,
    }

    _host.print_result(result_data, result.message)

@quantify.command('validate')
@_host.click.argument('output-dir', type=_host.click.Path(exists=True))
@_host.click.option('--mode', type=_host.click.Choice(['salmon', 'star']), default='salmon',
              help='Quantification mode')
@_host.click.option('--check-tpm/--no-check-tpm', default=True, help='Verify TPM matrix exists')
def quantify_validate(output_dir: str, mode: str, check_tpm: bool):
    """Validate pipeline output directory for completeness."""
    from .core import QuantificationWorkflow, QuantificationMode

    workflow = QuantificationWorkflow()

    _host.click.echo(f"Validating pipeline output: {output_dir}")
    _host.click.echo(f"  Mode: {mode}")
    _host.click.echo(f"  Check TPM: {check_tpm}")
    _host.click.echo()

    result = workflow.validate_pipeline(
        output_dir=Path(output_dir),
        mode=QuantificationMode(mode),
        check_tpm=check_tpm,
    )

    result_data = {
        'success': result.success,
        'is_valid': result.is_valid,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'completed_steps': result.completed_steps or [],
        'missing_steps': result.missing_steps or [],
        'issues': result.issues or [],
    }

    # Print detailed validation results
    if not _host._json_output:
        _host.click.echo(_host.click.style(f"{result.message}", fg='green' if result.is_valid else 'red'))
        if result.completed_steps:
            _host.click.echo("\nCompleted steps:")
            for step in result.completed_steps:
                _host.click.echo(f"  OK {step}")
        if result.missing_steps:
            _host.click.echo("\nMissing steps:")
            for step in result.missing_steps:
                _host.click.echo(f"  FAIL {step}", color='red')
        if result.issues:
            _host.click.echo("\nIssues found:")
            for issue in result.issues:
                _host.click.echo(f"  ! {issue}", color='yellow')

    _host.print_result(result_data, result.message)

@quantify.command('scan-fastq')
@_host.click.argument('fastq-dir', type=_host.click.Path(exists=True))
@_host.click.option('--suffix1', default='_R1', help='R1 FASTQ suffix pattern')
@_host.click.option('--suffix2', default='_R2', help='R2 FASTQ suffix pattern')
@_host.click.option('--single-end', is_flag=True, help='Single-end reads')
def quantify_scan_fastq(fastq_dir: str, suffix1: str, suffix2: str, single_end: bool):
    """Scan FASTQ directory and report structure."""
    from .core import QuantificationWorkflow

    workflow = QuantificationWorkflow()

    _host.click.echo(f"Scanning FASTQ directory: {fastq_dir}")
    _host.click.echo(f"  R1 suffix: {suffix1}")
    _host.click.echo(f"  R2 suffix: {suffix2}")
    _host.click.echo(f"  Single-end: {single_end}")
    _host.click.echo()

    result = workflow.scan_fastq(
        fastq_dir=Path(fastq_dir),
        suffix1=suffix1,
        suffix2=suffix2,
        single_end=single_end,
    )

    result_data = {
        'success': result.success,
        'sample_count': result.sample_count,
        'samples': result.samples or [],
        'issues': result.issues or [],
    }

    # Print detailed scan results
    if not _host._json_output:
        _host.click.echo(_host.click.style(result.message, fg='green' if result.success else 'red'))
        if result.samples:
            _host.click.echo(f"\n{len(result.samples)} samples found:")
            for i, sample in enumerate(result.samples[:20], 1):  # Show first 20
                _host.click.echo(f"  {i}. {sample}")
            if len(result.samples) > 20:
                _host.click.echo(f"  ... and {len(result.samples) - 20} more")
        if result.issues:
            _host.click.echo("\nIssues found:")
            for issue in result.issues:
                _host.click.echo(f"  ! {issue}", color='yellow')

    _host.print_result(result_data, result.message)

@_host.cli.group()
def hla_tcr():
    """Run HLA typing and TCR/BCR analysis."""
    pass

@hla_tcr.command('trust4')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--threads', '-t', default=8, help='Thread count')
@_host.click.option('--mode', type=_host.click.Choice(['single', 'batch']), default='batch', help='Execution mode')
def trust4_cmd(input_path: str, output: str, threads: int, mode: str):
    """Run TRUST4 TCR/BCR repertoire reconstruction."""
    from .hla_tcr import HLATCRAnalyzer, Trust4Mode

    analyzer = HLATCRAnalyzer()
    input_dir = Path(input_path)

    trust4_mode = Trust4Mode.SINGLE if mode == 'single' else Trust4Mode.BATCH

    _host.click.echo(f"Running TRUST4 analysis...")
    _host.click.echo(f"  Input: {input_path}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Mode: {mode}")
    _host.click.echo(f"  Threads: {threads}")
    _host.click.echo()

    result = analyzer.run_trust4(
        bam_dir=input_dir if input_dir.is_dir() else None,
        bam_file=input_dir if input_dir.is_file() else None,
        fastq_dir=input_dir,
        output_dir=Path(output),
        mode=trust4_mode,
        threads=threads,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'immune_data_file': str(result.immune_data_file) if result.immune_data_file else None,
        'indices_file': str(result.indices_file) if result.indices_file else None,
        'message': result.message,
        'duration_ms': result.duration_ms,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@hla_tcr.command('spechla')
@_host.click.option('--use-exon', '-u', type=_host.click.Choice([0, 1]), default=1, help='SpecHLA pipeline type (0=WGS, 1=exon/RNA)')
@_host.click.argument('bam-dir', type=_host.click.Path(exists=True), required=True)
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--threads', '-t', default=8, help='Thread count')
def spechla_cmd(use_exon: int, bam_dir: str, output: str, threads: int):
    """Run SpecHLA HLA typing."""
    from .hla_tcr import HLATCRAnalyzer, SpecHLAResult

    analyzer = HLATCRAnalyzer()

    _host.click.echo(f"Running SpecHLA...")
    _host.click.echo(f"  BAM directory: {bam_dir}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Threads: {threads}")
    _host.click.echo(f"  Mode: {'WGS' if use_exon else 'exon/RNA'}")
    _host.click.echo()

    result = analyzer.run_spechla(
        bam_dir=Path(bam_dir),
        output_dir=Path(output),
        threads=threads,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'hla_result_file': str(result.hla_result_file) if result.hla_result_file else None,
        'message': result.message,
        'duration_ms': result.duration_ms,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@hla_tcr.command('hla')
@_host.click.option('--bam-dir', '-b', type=_host.click.Path(exists=True), required=True, help='Directory containing BAM files')
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--reference', '-r', type=_host.click.Choice(['hg19', 'hg38']), default='hg38', help='Reference genome')
@_host.click.option('--threads', '-t', default=8, help='Thread count')
@_host.click.option('--use-wgs', '-w', is_flag=True, help='Use WGS mode')
def hla_typing_cmd(bam_dir: str, output: str, reference: str, threads: int, use_wgs: bool):
    """Run complete HLA typing workflow (ExtractHLA + SpecHLA)."""
    from .hla_tcr import HLATCRAnalyzer

    analyzer = HLATCRAnalyzer()

    _host.click.echo(f"Running HLA typing...")
    _host.click.echo(f"  BAM directory: {bam_dir}")
    _host.click.echo(f"  Output: {output}")
    _host.click.echo(f"  Reference: {reference}")
    _host.click.echo(f"  Threads: {threads}")
    _host.click.echo(f"  Mode: {'WGS' if use_wgs else 'exon/RNA'}")
    _host.click.echo()

    result = analyzer.run_hla_typing(
        bam_dir=Path(bam_dir),
        output_dir=Path(output),
        reference=reference,
        threads=threads,
        use_exon=1 if use_wgs else 0,
    )

    result_data = {
        'success': result.success,
        'output_dir': str(result.output_dir) if result.output_dir else None,
        'sample_count': result.sample_count,
        'spechla_result_dir': str(result.spechla_result_dir) if result.spechla_result_dir else None,
        'message': result.message,
        'duration_ms': result.duration_ms,
    }

    _host.print_result(result_data, result.message if result.success else "Failed")

@_host.cli.group()
def workflow():
    """Run individual workflow steps."""
    pass

@workflow.command('prepare-salmon')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output matrix file')
@_host.click.option('--return-feature', default='symbol', type=_host.click.Choice(['ENST','ENSG','symbol']),
              help='Gene feature to retain')
@_host.click.option('--remove-version', is_flag=True, help='Remove version suffix from gene IDs')
def prepare_salmon(input_path: str, output: str, return_feature: str, remove_version: bool):
    """Prepare Salmon data matrix."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.prepare_salmon(input_path, output, return_feature, remove_version)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('count2tpm')
@_host.click.argument('count-mat', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output TPM matrix file')
@_host.click.option('--efflength-csv', type=_host.click.Path(), help='Effective length CSV file')
@_host.click.option('--idtype', default='ensembl', type=_host.click.Choice(['ensembl','entrez','symbol','mgi']),
              help='Gene ID type')
@_host.click.option('--org', default='hsa', type=_host.click.Choice(['hsa','mmus']), help='Organism')
@_host.click.option('--source', default='local', type=_host.click.Choice(['local','biomart']),
              help='Gene length source')
@_host.click.option('--id', 'id_col', default='id', help='ID column name in effLength CSV')
@_host.click.option('--length', 'length_col', default='eff_length', help='Length column name')
@_host.click.option('--gene-symbol', 'gene_symbol_col', default='symbol', help='Symbol column name')
@_host.click.option('--check-data', is_flag=True, help='Check and remove missing values')
@_host.click.option('--remove-version', is_flag=True, help='Remove version suffix from gene IDs')
def count2tpm(count_mat: str, output: str, efflength_csv: str, idtype: str, org: str,
              source: str, id_col: str, length_col: str, gene_symbol_col: str,
              check_data: bool, remove_version: bool):
    """Convert count matrix to TPM."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.count2tpm(
        count_mat, output, efflength_csv, idtype, org, source,
        id_col, length_col, gene_symbol_col, check_data, remove_version
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('anno-eset')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output annotated file')
@_host.click.option('--annotation', required=True,
              type=_host.click.Choice(['anno_hug133plus2','anno_rnaseq','anno_illumina','anno_grch38']),
              help='Annotation key')
@_host.click.option('--annotation-file', type=_host.click.Path(), help='External annotation file')
@_host.click.option('--annotation-key', help='Key for external annotation file')
@_host.click.option('--symbol', default='symbol', help='Annotation symbol column')
@_host.click.option('--probe', default='id', help='Annotation probe column')
@_host.click.option('--method', default='mean', type=_host.click.Choice(['mean','sd','sum']),
              help='Duplicate handling method')
@_host.click.option('--remove-version', is_flag=True, help='Remove version suffix from gene IDs')
def anno_eset(input_path: str, output: str, annotation: str, annotation_file: str,
               annotation_key: str, symbol: str, probe: str, method: str, remove_version: bool):
    """Annotate expression set."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.anno_eset(
        input_path, output, annotation, symbol, probe, method,
        annotation_file, annotation_key, remove_version
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('calculate-sig-score')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output scores file')
@_host.click.option('--signature', required=True, help='Signature groups (comma-separated)')
@_host.click.option('--method', default='pca', type=_host.click.Choice(['pca','zscore','ssgsea','integration']),
              help='Scoring method')
@_host.click.option('--mini-gene-count', default=3, type=int, help='Minimum genes per signature')
@_host.click.option('--adjust-eset', is_flag=True, help='Apply additional filtering')
@_host.click.option('--parallel-size', default=1, type=int, help='Number of threads')
def calculate_sig_score(input_path: str, output: str, signature: str, method: str,
                        mini_gene_count: int, adjust_eset: bool, parallel_size: int):
    """Calculate signature scores."""
    # Split signature by comma or space
    sig_list = [s.strip() for s in signature.replace(',', ' ').split() if s.strip()]
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.calculate_sig_score(
        input_path, output, sig_list, method, mini_gene_count,
        adjust_eset, parallel_size
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('batch-salmon')
@_host.click.option('--index', required=True, type=_host.click.Path(exists=True), help='Salmon index path')
@_host.click.option('--path-fq', required=True, type=_host.click.Path(), help='FASTQ directory')
@_host.click.option('--path-out', required=True, type=_host.click.Path(), help='Output directory')
@_host.click.option('--suffix1', default='_1.fastq.gz', help='R1 suffix pattern')
@_host.click.option('--batch-size', default=1, type=int, help='Number of concurrent samples')
@_host.click.option('--num-threads', default=8, type=int, help='Threads per process')
@_host.click.option('--gtf', type=_host.click.Path(), help='Optional GTF file')
def batch_salmon(index: str, path_fq: str, path_out: str, suffix1: str,
                 batch_size: int, num_threads: int, gtf: str):
    """Batch-run Salmon quantification."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.batch_salmon(index, path_fq, path_out, suffix1, batch_size, num_threads, gtf)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('merge-salmon')
@_host.click.option('--path-salmon', required=True, type=_host.click.Path(exists=True),
              help='Salmon output directory')
@_host.click.option('--project', required=True, help='Output file prefix')
@_host.click.option('--num-processes', type=int, help='Number of processes for loading')
def merge_salmon(path_salmon: str, project: str, num_processes: int):
    """Merge Salmon quant.sf files."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.merge_salmon(path_salmon, project, num_processes)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('batch-star-count')
@_host.click.option('--index', required=True, type=_host.click.Path(exists=True), help='STAR index path')
@_host.click.option('--path-fq', required=True, type=_host.click.Path(), help='FASTQ directory')
@_host.click.option('--path-out', required=True, type=_host.click.Path(), help='Output directory')
@_host.click.option('--suffix1', default='_1.fastq.gz', help='R1 suffix pattern')
@_host.click.option('--batch-size', default=1, type=int, help='Number of samples per batch')
@_host.click.option('--num-threads', default=8, type=int, help='Threads per process')
def batch_star_count(index: str, path_fq: str, path_out: str, suffix1: str,
                     batch_size: int, num_threads: int):
    """Batch-run STAR with GeneCounts."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.batch_star_count(index, path_fq, path_out, suffix1, batch_size, num_threads)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('merge-star-count')
@_host.click.option('--path', required=True, type=_host.click.Path(exists=True), help='STAR output directory')
@_host.click.option('--project', required=True, help='Output file prefix')
def merge_star_count(path: str, project: str):
    """Merge STAR *_ReadsPerGene.out.tab files."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.merge_star_count(path, project)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('fastq-qc')
@_host.click.option('--path1-fastq', required=True, type=_host.click.Path(), help='FASTQ input directory')
@_host.click.option('--path2-fastp', required=True, type=_host.click.Path(), help='Output directory')
@_host.click.option('--num-threads', default=8, type=int, help='Number of threads')
@_host.click.option('--suffix1', default='_1.fastq.gz', help='R1 suffix pattern')
@_host.click.option('--batch-size', default=1, type=int, help='Number of concurrent samples')
@_host.click.option('--se', is_flag=True, help='Single-end mode')
@_host.click.option('--length-required', default=50, type=int, help='Minimum read length')
def fastq_qc(path1_fastq: str, path2_fastp: str, num_threads: int, suffix1: str,
              batch_size: int, se: bool, length_required: int):
    """Run FASTQ quality control."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.fastq_qc(path1_fastq, path2_fastp, num_threads, suffix1, batch_size, se, length_required)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('log2-eset')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output file')
def log2_eset(input_path: str, output: str):
    """Apply log2(x+1) to expression matrix."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.log2_eset(input_path, output)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('tme-cluster')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output file')
@_host.click.option('--features', help='Feature columns (e.g., "1:22")')
@_host.click.option('--pattern', help='Regex pattern for feature columns')
@_host.click.option('--id', help='Sample ID column name')
@_host.click.option('--scale/--no-scale', default=True, help='Z-score scaling')
@_host.click.option('--min-nc', default=2, type=int, help='Minimum clusters')
@_host.click.option('--max-nc', default=6, type=int, help='Maximum clusters')
@_host.click.option('--max-iter', default=10, type=int, help='Max iterations')
@_host.click.option('--tol', default=1e-4, type=float, help='Convergence tolerance')
@_host.click.option('--print-intermediate', is_flag=True, help='Print intermediate results')
@_host.click.option('--input-sep', help='Input field separator')
@_host.click.option('--output-sep', help='Output field separator')
def tme_cluster(input_path: str, output: str, features: str, pattern: str, id: str,
                scale: bool, min_nc: int, max_nc: int, max_iter: int, tol: float,
                print_intermediate: bool, input_sep: str, output_sep: str):
    """Run TME clustering."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.tme_cluster(
        input_path, output, features, pattern, id, scale, min_nc, max_nc,
        max_iter, tol, print_intermediate, input_sep, output_sep
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('nmf-cluster')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output directory')
@_host.click.option('--kmin', default=2, type=int, help='Minimum k value')
@_host.click.option('--kmax', default=8, type=int, help='Maximum k value')
@_host.click.option('--features', help='Feature columns (e.g., "2-10")')
@_host.click.option('--log1p', is_flag=True, help='Apply log1p transform')
@_host.click.option('--normalize', is_flag=True, help='Apply L1 normalization')
@_host.click.option('--shift', type=float, help='Shift values to make non-negative')
@_host.click.option('--random-state', default=42, type=int, help='Random state')
@_host.click.option('--max-iter', default=1000, type=int, help='Max iterations')
@_host.click.option('--skip-k-2', is_flag=True, help='Skip k=2')
def nmf_cluster(input_path: str, output: str, kmin: int, kmax: int, features: str,
                log1p: bool, normalize: bool, shift: float, random_state: int,
                max_iter: int, skip_k_2: bool):
    """Run NMF-based clustering."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.nmf_cluster(
        input_path, output, kmin, kmax, features, log1p, normalize, shift,
        random_state, max_iter, skip_k_2
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('mouse2human')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output file')
@_host.click.option('--is-matrix', is_flag=True, help='Input is a matrix (genes x samples)')
@_host.click.option('--column-of-symbol', help='Column with gene symbols')
@_host.click.option('--verbose', is_flag=True, help='Verbose output')
@_host.click.option('--sep', help='Input separator')
@_host.click.option('--out-sep', help='Output separator')
@_host.click.option('--progress/--no-progress', default=True, help='Show progress bar')
def mouse2human(input_path: str, output: str, is_matrix: bool, column_of_symbol: str,
                verbose: bool, sep: str, out_sep: str, progress: bool):
    """Convert mouse gene symbols to human symbols."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.mouse2human(
        input_path, output, is_matrix, column_of_symbol, verbose, sep, out_sep, progress
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('remove-version')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output file')
@_host.click.option('--is-matrix', is_flag=True, help='Input is a matrix (genes x samples)')
@_host.click.option('--column-of-symbol', help='Column with gene symbols')
@_host.click.option('--verbose', is_flag=True, help='Verbose output')
@_host.click.option('--sep', help='Input separator')
@_host.click.option('--out-sep', help='Output separator')
def remove_version(input_path: str, output: str, is_matrix: bool, column_of_symbol: str,
                   verbose: bool, sep: str, out_sep: str):
    """Remove version suffixes from gene IDs."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.remove_version(
        input_path, output, is_matrix, column_of_symbol, verbose, sep, out_sep
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('mouse2human-eset')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output file')
@_host.click.option('--is-matrix', is_flag=True, help='Input is a matrix (genes x samples)')
@_host.click.option('--column-of-symbol', help='Column with gene symbols')
@_host.click.option('--verbose', is_flag=True, help='Verbose output')
@_host.click.option('--sep', help='Input separator')
@_host.click.option('--out-sep', help='Output separator')
@_host.click.option('--progress/--no-progress', default=True, help='Show progress bar')
def mouse2human_eset(input_path: str, output: str, is_matrix: bool, column_of_symbol: str,
                     verbose: bool, sep: str, out_sep: str, progress: bool):
    """Convert mouse gene symbols to human symbols for expression set."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.mouse2human_eset(
        input_path, output, is_matrix, column_of_symbol, verbose, sep, out_sep, progress
    )
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")

@workflow.command('lr-cal')
@_host.click.argument('input-path', type=_host.click.Path(exists=True))
@_host.click.option('--output', '-o', type=_host.click.Path(), required=True, help='Output file')
@_host.click.option('--data-type', default='tpm', type=_host.click.Choice(['count','tpm']),
              help='Input data type')
@_host.click.option('--id-type', default='ensembl', help='Gene ID type')
@_host.click.option('--cancer-type', default='pancan', help='Cancer type')
@_host.click.option('--verbose', is_flag=True, help='Verbose output')
def lr_cal(input_path: str, output: str, data_type: str, id_type: str, cancer_type: str,
            verbose: bool):
    """Calculate ligand-receptor interactions."""
    executor = _host.WorkflowExecutor(verbose=not _host._json_output)
    result = executor.lr_cal(input_path, output, data_type, id_type, cancer_type, verbose)
    _host.print_result(result.to_dict(), result.message if result.success else "Failed")
