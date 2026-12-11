"""Offline `nextflow run` checks of main.nf's wiring: the pre-flight checks, where the VDS is written, base VDS
choice, the no-op for an already-combined SG set, registration, densifying, the run records, and the dataset and seqr
VCFs split from an existing VQSR checkpoint.
Placeholder files stand in for gVCFs. Most runs are stubs; three real runs swap in fake executables to check the
commands as rendered. The tests are skipped when nextflow isn't on PATH."""

import csv
import json
import random
import re
import shutil
import subprocess
from pathlib import Path

import pytest
from build_samplesheet import vds_name, write_sheet
from conftest import PROJECT, touch

pytestmark = pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')

MAIN_NF = Path(__file__).parents[1] / 'main.nf'
# the default Dataproc Hail version, as nextflow.config sets it
HAIL_VERSION = re.search(
    r"^\s*dataproc_hail_version\s*=\s*'([^']+)'",
    (MAIN_NF.parent / 'nextflow.config').read_text(),
    re.MULTILINE,
).group(1)
SGS = ['CPG1', 'CPG2', 'CPG3']
RUN_DIR = Path('genome/combiner_samplesheets/local-test')


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


@pytest.fixture
def sheet(tmp_path) -> Path:
    """A sample sheet of local placeholder gVCFs, each with its index."""
    data = tmp_path / 'data'
    rows = []
    for sg_id in SGS:
        touch(data / f'{sg_id}.g.vcf.gz.tbi')
        rows.append(
            {
                'sg_id': sg_id,
                'gvcf': touch(data / f'{sg_id}.g.vcf.gz'),
                'dataset': PROJECT,
                'participant': f'{sg_id}-EXT',
            }
        )
    path = tmp_path / 'sheet.tsv'
    write_sheet(rows, str(path))
    return path


@pytest.fixture
def run(tmp_path, sheet):
    """
    Run main.nf for --cohorts, by default in stub mode; returns (result, output_root, trace rows).
    BUILD_SAMPLESHEET's stub copies a sheet (named for its VDS), a base VDS and the registered VDSs, from a fixtures
    directory, as if Metamist had returned them.
    """

    def _run(
        *args: str,
        base: str = '',
        registered: tuple = (),
        refresh: tuple = (),
        inputs: tuple = ('--cohorts', 'COH1,COH2'),
        stub: bool = True,
    ):
        fixtures = tmp_path / 'fixtures'
        shutil.rmtree(fixtures, ignore_errors=True)
        fixtures.mkdir()
        shutil.copy(sheet, fixtures / f'{vds_name(SGS, list(refresh))}.tsv')
        if refresh:
            args = ('--refresh', ','.join(refresh), *args)
        (fixtures / 'base_vds.txt').write_text(f'{base}\n' if base else '')
        (fixtures / 'registered_vds.txt').write_text(''.join(f'{path}\n' for path in registered))
        config = tmp_path / 'fixtures.config'
        config.write_text(f"process {{\n    withName: 'BUILD_SAMPLESHEET' {{ ext.fixtures = '{fixtures}' }}\n}}\n")

        out = tmp_path / 'results'
        trace = tmp_path / 'trace.txt'
        trace.unlink(missing_ok=True)
        result = subprocess.run(
            [
                'nextflow', 'run', str(MAIN_NF), *(['-stub'] if stub else []), '-profile', 'test',
                '-with-trace', str(trace),
                '-c', str(config),
                *inputs,
                '--dataset', PROJECT,
                '--sequencing_type', 'genome',
                '--output_root', str(out),
                *args,
            ],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            check=False,
        )  # fmt: skip
        tasks = read_tsv(trace) if trace.exists() else []
        return result, out, tasks

    return _run


def task_names(tasks: list[dict], process: str) -> list[str]:
    return [t['name'] for t in tasks if t['name'].split(' ')[0].endswith(process)]


def task_output(tmp_path: Path, tasks: list[dict], process: str, name: str = '.command.out') -> str:
    workdir = next(t for t in tasks if t['name'].startswith(process))['hash']
    return next((tmp_path / 'work').glob(f'{workdir}*/{name}')).read_text()


def vds_path(out: Path, refresh: list[str] | None = None) -> Path:
    """Where a run writes its VDS: named for its sheet, so for its SGs and refresh IDs."""
    return out / 'genome' / 'vds' / f'{vds_name(SGS, refresh or [])}.vds'


def densify_dir(refresh: list[str] | None = None) -> str:
    """Where densifying the run's VDS writes: the temp bucket, named for the VDS."""
    name = vds_name(SGS, refresh or [])
    return f'gs://cpg-ds-main-tmp/genome/nf-combine/densify/{name}'


def after(words: list[str], flag: str) -> str:
    """The value following a flag in a rendered command."""
    return words[words.index(flag) + 1]


# a fake submitter for runs that shouldn't reach Dataproc: if one does, it fails offline rather than calling GCS
NO_DATAPROC = 'echo "submit_hail.py ran: this run should not submit to Dataproc" >&2; exit 1'


def install_fakes(tmp_path: Path, fakes: dict[str, str]) -> Path:
    """
    Write fake executables that record their arguments to `<name>.args` then run their body, and a config putting
    them first on each task's PATH.

    Args:
        tmp_path: The test's temporary directory.
        fakes: Executable name to the bash run after recording its arguments.

    Returns:
        The Nextflow config to pass with `-c`.
    """
    fake = tmp_path / 'fake'
    for name, body in fakes.items():
        touch(fake / name)
        (fake / name).write_text(f'#!/bin/bash\necho "$@" > {name}.args\n{body}\n')
        (fake / name).chmod(0o755)
    config = tmp_path / 'fake.config'
    config.write_text(f"process.beforeScript = 'export PATH={fake}:$PATH'\n")
    return config


def written_vds(out: Path) -> Path:
    # output_root is under a symlinked tmp dir on macOS
    return Path(json.loads((out / RUN_DIR / 'output.json').read_text())['vds']).resolve()


def test_run_writes_the_vds_its_sheet_is_named_for(run):
    result, out, tasks = run(refresh=('CPG2',))
    assert result.returncode == 0, result.stdout + result.stderr
    assert len(task_names(tasks, 'COMBINE')) == 1
    assert written_vds(out) == vds_path(out, refresh=['CPG2']).resolve()
    assert json.loads((out / RUN_DIR / 'output.json').read_text())['base_vds'] == ''
    assert (out / RUN_DIR / 'combine_report.json').exists()
    assert (out / RUN_DIR / 'samplesheet.tsv').exists()


def test_the_new_vds_is_densified(run):
    result, out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert len(task_names(tasks, 'DENSIFY')) == 1
    record = json.loads((out / RUN_DIR / 'densify_output.json').read_text())
    assert Path(record['vds']).resolve() == vds_path(out).resolve()
    assert record['mt'] == f'{densify_dir()}/{vds_name(SGS, [])}.mt'


def test_an_existing_vds_is_densified_without_combining(run):
    _result, out, _tasks = run()
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    result, out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'already exists and is registered' in result.stderr
    assert not task_names(tasks, 'COMBINE')
    assert len(task_names(tasks, 'DENSIFY')) == 1


def test_an_existing_unregistered_vds_fails_the_run(run):
    _result, out, _tasks = run()
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    result, out, tasks = run('--register', 'true', registered=('gs://b/other.vds',))
    assert result.returncode != 0
    assert "exists, but isn't registered in ds" in result.stdout + result.stderr
    assert not task_names(tasks, 'COMBINE')
    assert not task_names(tasks, 'DENSIFY')


def test_an_existing_registered_vds_is_densified_without_combining(run):
    _result, out, _tasks = run()
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    result, out, tasks = run('--register', 'true', registered=(str(vds_path(out)),))
    assert result.returncode == 0, result.stdout + result.stderr
    assert not task_names(tasks, 'COMBINE')
    assert len(task_names(tasks, 'DENSIFY')) == 1


def test_run_builds_on_the_discovered_base_and_registers(run, tmp_path):
    base = tmp_path / 'base.vds'
    base.mkdir()
    result, out, tasks = run('--register', 'true', base=str(base), refresh=('CPG1',))
    assert result.returncode == 0, result.stdout + result.stderr
    assert len(task_names(tasks, 'BUILD_SAMPLESHEET')) == 1

    cluster = json.loads((out / RUN_DIR / 'output.json').read_text())
    assert cluster['base_vds'] == str(base)
    register = task_output(tmp_path, tasks, 'COMBINE')
    assert '--dry --project ds ' in register
    assert '--type vds --cohorts COH1 COH2 ' in register
    assert 'sequencing_type=genome ar-guid=local-test' in register
    assert f'base_vds={base}' in register
    assert 'refresh=CPG1' in register


def test_register_false_skips_registration(run, tmp_path):
    result, _out, tasks = run('--register', 'false')
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'metamist_registration' not in task_output(tmp_path, tasks, 'COMBINE')


def test_force_ignores_the_discovered_base(run, tmp_path):
    base = tmp_path / 'base.vds'
    base.mkdir()
    result, out, _tasks = run('--force', 'true', base=str(base))
    assert result.returncode == 0, result.stdout + result.stderr
    assert json.loads((out / RUN_DIR / 'output.json').read_text())['base_vds'] == ''


def test_real_commands_as_rendered(run, sheet, tmp_path):
    """
    A real (not stub) cohort run, with build_samplesheet.py, submit_hail.py and python3 replaced by fakes on PATH:
    the sheet is copied in, and the submitter and registration only record their arguments. The one fake submitter
    writes the outputs of both COMBINE and DENSIFY.
    """
    base = tmp_path / 'base.vds'
    base.mkdir()
    fakes = {
        'build_samplesheet.py': (
            f'cp {sheet} {vds_name(SGS, ["CPG3"])}.tsv; echo {base} > base_vds.txt; touch registered_vds.txt'
        ),
        'submit_hail.py': (
            'for f in output.json combine_report.json densify_output.json; do echo {} > $f; done; '
            'touch sites_only.manifest separate_header.manifest whole_fragments.manifest'
        ),
        'python3': '',
    }
    config = install_fakes(tmp_path, fakes)

    result, out, tasks = run('-c', str(config), '--register', 'true', '--refresh', 'CPG3', stub=False)
    assert result.returncode == 0, result.stdout + result.stderr

    build = task_output(tmp_path, tasks, 'BUILD_SAMPLESHEET', 'build_samplesheet.py.args')
    assert build.split() == [
        '--project', 'ds', '--sequencing-type', 'genome', '--cohorts', 'COH1', 'COH2', '--refresh', 'CPG3',
    ]  # fmt: skip

    name = vds_name(SGS, ['CPG3'])
    vds = str(vds_path(out, refresh=['CPG3']).resolve())
    submit = task_output(tmp_path, tasks, 'COMBINE', 'submit_hail.py.args')
    words = submit.split()
    own, hail = words[: words.index('--')], words[words.index('--') + 1 :]
    assert after(own, '--cluster-name') == 'combine-local-test'
    assert after(own, '--script').endswith('/bin/combiner.py')  # the Hail script was found on PATH
    assert after(own, '--pyfiles').endswith('nf_combine_hail')
    assert after(own, '--files') == f'{name}.tsv'
    assert [str(Path(p).resolve()) for p in own[own.index('--complete') + 1 : own.index('--fetch')]] == [
        f'{vds}/reference_data/_SUCCESS', f'{vds}/variant_data/_SUCCESS',
    ]  # fmt: skip
    assert own[own.index('--fetch') + 1 : own.index('--fetch') + 3] == [
        f'gs://cpg-ds-main-tmp/genome/nf-combine/combine_reports/{name}.json', 'combine_report.json',
    ]  # fmt: skip
    assert f'base_vds={base}' in own
    assert after(own, '--temp-bucket') == 'gs://cpg-ds-main-tmp'
    assert '--preemptible-secondary-workers' in own
    assert after(own, '--hail-version') == HAIL_VERSION
    assert ' --labels ar-guid=local-test compute-category=dataproc dataset=ds ' in submit

    assert after(hail, '--samplesheet') == f'{name}.tsv'
    assert str(Path(after(hail, '--out')).resolve()) == vds
    assert after(hail, '--temp_dir') == 'gs://cpg-ds-main-tmp/genome/nf-combine'
    assert after(hail, '--base_vds') == str(base)
    assert after(hail, '--refresh') == 'CPG3'
    assert after(hail, '--intervals').startswith('gs://cpg-common-main/rd_references/genome_combiner_intervals/')
    assert '--force' not in hail

    densify = task_output(tmp_path, tasks, 'DENSIFY', 'submit_hail.py.args').split()
    own, hail = densify[: densify.index('--')], densify[densify.index('--') + 1 :]
    assert after(own, '--cluster-name') == 'densify-local-test'
    assert after(own, '--script').endswith('/bin/densify.py')
    assert after(own, '--pyfiles').endswith('nf_combine_hail')
    assert own[own.index('--complete') + 1 : own.index('--fetch')] == [
        f'{densify_dir(["CPG3"])}/{name}.mt/_SUCCESS',
        f'{densify_dir(["CPG3"])}/{name}.vcf.bgz/shard-manifest.txt',
        f'{densify_dir(["CPG3"])}/{name}_separate.vcf.bgz/shard-manifest.txt',
        f'{densify_dir(["CPG3"])}/{name}_full.vcf.bgz/shard-manifest.txt',
    ]
    assert str(Path(after(hail, '--vds')).resolve()) == vds
    assert after(hail, '--intervals').startswith('gs://cpg-common-main/rd_references/genome_combiner_intervals/500_')
    assert after(hail, '--checkpoint') == f'{densify_dir(["CPG3"])}/{name}_checkpoint.mt'
    assert after(hail, '--out') == f'{densify_dir(["CPG3"])}/{name}.mt'
    assert after(hail, '--sites_only') == f'{densify_dir(["CPG3"])}/{name}.vcf.bgz'
    assert after(hail, '--separate_header') == f'{densify_dir(["CPG3"])}/{name}_separate.vcf.bgz'
    assert after(hail, '--whole_fragments') == f'{densify_dir(["CPG3"])}/{name}_full.vcf.bgz'

    register = task_output(tmp_path, tasks, 'COMBINE', 'python3.args')
    assert register.startswith('-m cpg_utils.metamist_registration --project ds --output ')
    assert '--type vds --cohorts COH1 COH2 ' in register
    assert register.strip().endswith(f'--meta sequencing_type=genome ar-guid=local-test base_vds={base} refresh=CPG3')


@pytest.mark.parametrize(
    ('args', 'message'),
    [
        (('--sequencing_type', 'wgs'), "--sequencing_type must be genome or exome, got 'wgs'"),
        (('--accessLevel', 'prod'), "--accessLevel must be full, standard or test, got 'prod'"),
        (('--force', 'yes'), 'Parameter `force` with type Boolean cannot be assigned to yes'),
        (('--force', 'true', '--base_vds', 'gs://b/x.vds'), '--force makes a fresh build'),
    ],
)
def test_invalid_params_fail_early(run, args, message):
    result, _out, tasks = run(*args)
    assert result.returncode != 0
    assert message in result.stdout + result.stderr
    assert not tasks


def test_cohorts_are_required(run):
    result, _out, tasks = run(inputs=())
    assert result.returncode != 0
    assert 'Parameter `cohorts` is required' in result.stdout + result.stderr
    assert not tasks


def test_missing_dataproc_settings_fail_early(run, tmp_path):
    # the test profile sets placeholders, and an empty value can't be passed on the command line
    unset = tmp_path / 'unset.config'
    unset.write_text('params.cpg_container = null\n')
    result, _out, tasks = run('-c', str(unset))
    assert result.returncode != 0
    assert 'Parameter `cpg_container` is required' in result.stdout + result.stderr
    assert not tasks


@pytest.mark.parametrize('use', ['combiner', 'densify'])
def test_exome_needs_exome_intervals(run, tmp_path, use):
    unset = tmp_path / 'unset.config'
    unset.write_text(f'params.exome_{use}_intervals = null\n')
    result, _out, tasks = run('-c', str(unset), '--sequencing_type', 'exome')
    assert result.returncode != 0
    assert f'No {use} intervals set for exome: set --exome_{use}_intervals' in result.stdout + result.stderr
    assert not tasks


def test_intervals_must_be_in_gcs(run):
    result, _out, tasks = run('--genome_densify_intervals', 'local.bed')
    assert result.returncode != 0
    assert "--genome_densify_intervals must be a gs:// path, got 'local.bed'" in result.stdout + result.stderr
    assert not tasks


def dataset_vcf(out: Path, suffix: str = '') -> Path:
    """Where a run writes the ds dataset's VCF (suffix '_seqr': its seqr VCF), named for the VDS."""
    return out / PROJECT / 'genome' / 'joint_vcf' / f'{vds_name(SGS, [])}{suffix}.vcf.bgz'


def test_a_vds_whose_dataset_vcfs_all_exist_is_not_densified(run, tmp_path):
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    touch(dataset_vcf(out))
    result, _out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert "it isn't densified" in result.stdout + result.stderr
    assert not task_names(tasks, 'DENSIFY')


def checkpoint_dir(out: Path) -> Path:
    """Where the run's VDS's VQSR checkpoint is kept: <output_root>/<dataset>-tmp/genome for local runs, named for
    the VDS.
    """
    return out / f'{PROJECT}-tmp' / 'genome' / 'nf-combine' / 'vqsr' / vds_name(SGS, []) / 'annotated'


def write_checkpoint(out: Path, count: int = 3) -> list[Path]:
    """A VQSR checkpoint of empty placeholder annotated fragments, and its manifest. Returns the fragments."""
    fragments = [checkpoint_dir(out) / f'part-{i:05d}-cccc.annotated.vcf.bgz' for i in range(count)]
    for fragment in fragments:
        touch(fragment)
    (checkpoint_dir(out) / 'manifest.txt').write_text(''.join(f'{fragment.name}\n' for fragment in fragments))
    return fragments


def test_a_vds_whose_vqsr_checkpoint_exists_is_split_not_densified(run, tmp_path):
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    fragments = write_checkpoint(out)
    result, out, tasks = run('--vqsr', 'true', '--split_fragments_per_job', '2')
    assert result.returncode == 0, result.stdout + result.stderr
    logged = result.stdout + result.stderr
    assert "isn't densified, and the dataset VCFs are split from its annotated fragments" in logged
    assert not task_names(tasks, 'DENSIFY')
    # 3 annotated fragments, 2 a chunk
    assert len(task_names(tasks, 'SPLIT_DATASET_FRAGMENTS')) == 2
    assert len(task_names(tasks, 'COMPOSE_DATASET_VCF')) == 1
    assert not task_names(tasks, 'REHEADER_VCF')
    compose = task_output(tmp_path, tasks, 'COMPOSE_DATASET_VCF')
    temp_dir = out / f'{PROJECT}-tmp' / 'genome' / 'nf-combine' / 'dataset_vcf' / vds_name(SGS, [])
    assert f'would compose {len(fragments)} fragments of ds in {temp_dir}, to {dataset_vcf(out)}' in compose


def test_without_vqsr_an_existing_checkpoint_is_not_split(run, tmp_path):
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    write_checkpoint(out)
    result, _out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert not task_names(tasks, 'DENSIFY')
    assert not task_names(tasks, 'SPLIT_DATASET_FRAGMENTS')
    assert not task_names(tasks, 'COMPOSE_DATASET_VCF')


def test_an_existing_dataset_vcf_is_not_split_again(run, tmp_path):
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    write_checkpoint(out)
    touch(dataset_vcf(out))
    result, _out, tasks = run('--vqsr', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'the ds VCF is already done' in result.stdout + result.stderr
    assert not task_names(tasks, 'SPLIT_DATASET_FRAGMENTS')


def test_a_missing_seqr_vcf_is_reheadered_not_split_from_the_checkpoint(run, tmp_path):
    """The dataset VCF exists, so the seqr VCF is made from it, and the checkpoint isn't split."""
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    write_checkpoint(out)
    touch(dataset_vcf(out))
    result, out, tasks = run('--vqsr', 'true', '--seqr_vcf', PROJECT)
    assert result.returncode == 0, result.stdout + result.stderr
    assert not task_names(tasks, 'DENSIFY')
    assert not task_names(tasks, 'SPLIT_DATASET_FRAGMENTS')
    assert not task_names(tasks, 'COMPOSE_DATASET_VCF')
    assert len(task_names(tasks, 'REHEADER_VCF')) == 1
    assert str(dataset_vcf(out, '_seqr')) in task_output(tmp_path, tasks, 'REHEADER_VCF')


def test_a_seqr_vcf_is_reheadered_from_the_dataset_vcf_just_composed(run, tmp_path):
    """Neither VCF exists: the dataset VCF alone is composed, then the seqr VCF is made from it."""
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    write_checkpoint(out)
    result, out, tasks = run('--vqsr', 'true', '--seqr_vcf', PROJECT)
    assert result.returncode == 0, result.stdout + result.stderr
    compose = task_output(tmp_path, tasks, 'COMPOSE_DATASET_VCF')
    assert compose.strip().endswith(f', to {dataset_vcf(out)}')
    assert len(task_names(tasks, 'REHEADER_VCF')) == 1
    reheader = task_output(tmp_path, tasks, 'REHEADER_VCF')
    assert f'would reheader {dataset_vcf(out)} with participant IDs, to {dataset_vcf(out, "_seqr")}' in reheader


def test_only_datasets_missing_a_vcf_are_split(run, sheet, tmp_path):
    rows = read_tsv(sheet)
    rows[2]['dataset'] = 'ds2'
    write_sheet(rows, str(sheet))
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    write_checkpoint(out)
    touch(dataset_vcf(out))
    result, _out, tasks = run('--vqsr', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    split = task_output(tmp_path, tasks, 'SPLIT_DATASET_FRAGMENTS')
    assert "into ds2's fragments" in split
    assert "into ds's fragments" not in split
    assert task_names(tasks, 'COMPOSE_DATASET_VCF') == ['COMPOSE_DATASET_VCF (' + f'{vds_name(SGS, [])}_ds2)']


CONTIGS = {'chr1': 400_000, 'chr2': 200_000}


def write_callset(path: Path, samples: list[str]) -> None:
    """
    An uncompressed annotated callset over a few BGZF blocks. Some genotypes are half-missing (./1), so some rows'
    only alt is in one, and chr1 has no records between 150 kb and 200 kb. AC and AN are made up, to check they're
    left as they are.
    """
    rng = random.Random(3)  # noqa: S311 - a fixed seed, not cryptography
    lines = [
        '##fileformat=VCFv4.2',
        *(f'##contig=<ID={name},length={length}>' for name, length in CONTIGS.items()),
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *samples]),
    ]
    for contig, length in CONTIGS.items():
        pos = 0
        while (pos := pos + rng.randint(20, 120)) < length:
            if contig == 'chr1' and 150_000 < pos <= 200_000:
                continue
            gts = [rng.choice(['0/0', '0/0', '0/1', '1/1', './.', './1']) for _ in samples]
            lines.append('\t'.join([contig, str(pos), '.', 'A', 'G', '.', 'PASS', 'AC=99;AN=999', 'GT', *gts]))
    path.write_text('\n'.join(lines) + '\n')


def has_wait_n() -> bool:
    """Whether /bin/bash, the processes' shell (conf/base.config), has `wait -n` (bash 4.3+): macOS' bash 3 doesn't."""
    probe = subprocess.run(['/bin/bash', '-c', 'sleep 0 & wait -n'], capture_output=True, check=False)
    return probe.returncode == 0


GCLOUD_FAKE = r"""
echo "$(basename "$0") $*" >> calls.log
# gcloud storage, on local paths: cp (from stdin with -, or a list on stdin with -I) and objects compose
if [[ $1 == storage && $2 == cp ]]; then
    shift 2
    if [[ $1 == -I ]]; then
        while read -r src; do cp "$src" "$2"; done
        exit 0
    fi
    dest=${@: -1}
    if [[ $dest == */ ]]; then mkdir -p "$dest"; else mkdir -p "$(dirname "$dest")"; fi
    if [[ $1 == - ]]; then cat > "$dest"; else cp "${@:1:$#-1}" "$dest"; fi
elif [[ $1 == storage && $2 == objects && $3 == compose ]]; then
    shift 3
    dest=${@: -1}
    mkdir -p "$(dirname "$dest")"
    cat "${@:1:$#-1}" > "$dest.part"
    mv "$dest.part" "$dest"
fi
"""


@pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ('bcftools', 'tabix')), reason='bcftools or tabix not installed'
)
@pytest.mark.skipif(not has_wait_n(), reason='/bin/bash has no wait -n (bash 4.3+), which SPLIT_DATASET_FRAGMENTS uses')
@pytest.mark.parametrize('preferred', [None, 'CPG2'])
def test_real_split_and_compose(run, sheet, tmp_path, preferred):  # noqa: PLR0915
    """
    A real (not stub) run whose VDS and VQSR checkpoint already exist, so it only splits, composes and reheaders
    (nothing is densified), with real bcftools, merge_tbi.py and write_compose_script.py, and gcloud faked on local
    paths. ds has CPG1 and CPG2, and a seqr VCF, reheadered from its composed dataset VCF; ds2 has CPG3. Each VCF must
    hold exactly the records `bcftools view --min-ac 1` keeps for its SGs, and its index must find them as tabix's own
    index does. With a preferred SG, CPG1 and CPG2 are one participant's, P1, and the seqr VCF holds only CPG2, with
    its SG ID replaced by P1.
    """
    rows = read_tsv(sheet)
    rows[2]['dataset'] = 'ds2'
    preference = ('--seqr_preferred_sgs', preferred) if preferred else ()
    if preferred:
        rows[0]['participant'] = rows[1]['participant'] = 'P1'
    write_sheet(rows, str(sheet))
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')

    # the checkpoint: the callset cut into annotated fragments, one of them empty
    callset = tmp_path / 'callset.vcf'
    write_callset(callset, SGS)
    regions = ['chr1:1-150000', 'chr1:150001-200000', 'chr1:200001-400000,chr2']
    checkpoint_dir(out).mkdir(parents=True)
    names = []
    for i, region in enumerate(regions):
        names.append(f'part-{i:05d}-cccc.annotated.vcf.bgz')
        subprocess.run(
            ['bcftools', 'view', '--no-version', '-t', region, '-Oz', '-o', checkpoint_dir(out) / names[-1], callset],
            check=True,
        )
    (checkpoint_dir(out) / 'manifest.txt').write_text(''.join(f'{name}\n' for name in names))

    fakes = {
        'build_samplesheet.py': f'cp {sheet} {vds_name(SGS, [])}.tsv; touch base_vds.txt registered_vds.txt',
        'submit_hail.py': NO_DATAPROC,
        'gcloud': GCLOUD_FAKE,
    }
    config = install_fakes(tmp_path, fakes)
    result, out, tasks = run(
        '-c', str(config), '--vqsr', 'true', '--split_fragments_per_job', '2', '--seqr_vcf', PROJECT, *preference,
        stub=False,
    )  # fmt: skip
    assert result.returncode == 0, result.stdout + result.stderr
    assert not task_names(tasks, 'DENSIFY')
    assert len(task_names(tasks, 'SPLIT_DATASET_FRAGMENTS')) == 2
    assert len(task_names(tasks, 'COMPOSE_DATASET_VCF')) == 2
    assert task_names(tasks, 'REHEADER_VCF') == ['REHEADER_VCF (' + f'{vds_name(SGS, [])}_ds)']

    ds2_vcf = out / 'ds2' / 'genome' / 'joint_vcf' / f'{vds_name(SGS, [])}.vcf.bgz'
    # each VCF, the SGs whose genotypes it holds, and its header IDs: SG IDs, or participant IDs in the seqr VCF
    outputs = [
        (dataset_vcf(out), ['CPG1', 'CPG2'], ['CPG1', 'CPG2']),
        (
            dataset_vcf(out, '_seqr'),
            *((['CPG2'], ['P1']) if preferred else (['CPG1', 'CPG2'], ['CPG1-EXT', 'CPG2-EXT'])),
        ),
        (ds2_vcf, ['CPG3'], ['CPG3']),
    ]
    for i, (vcf, sgs, header_ids) in enumerate(outputs):
        assert Path(f'{vcf}.tbi').exists()
        query = subprocess.run(['bcftools', 'query', '-l', vcf], check=True, capture_output=True, text=True)
        assert query.stdout.split() == header_ids

        expected = tmp_path / f'expected_{i}.vcf.bgz'
        subprocess.run(
            ['bcftools', 'view', '--no-version', '--no-update', '-s', ','.join(sgs), '--min-ac', '1',
             '-Oz', '-o', expected, callset],
            check=True,
        )  # fmt: skip
        subprocess.run(['tabix', '-p', 'vcf', expected], check=True)
        for region in ['chr1', 'chr2', 'chr1:140000-260000', 'chr1:150001-200000', 'chr2:1000-1500', 'chr1:5-5000']:
            got = subprocess.run(['bcftools', 'view', '-H', '-r', region, vcf], check=True, capture_output=True)
            want = subprocess.run(['bcftools', 'view', '-H', '-r', region, expected], check=True, capture_output=True)
            assert got.stdout == want.stdout, (vcf.name, region)
        whole = subprocess.run(['bcftools', 'view', '-H', vcf], check=True, capture_output=True, text=True).stdout
        want = subprocess.run(['bcftools', 'view', '-H', expected], check=True, capture_output=True, text=True)
        assert whole == want.stdout
        assert whole.count('\n') > 1000
        assert 'AC=99;AN=999' in whole

    # leaving CPG1 out drops the rows where only it has an alt allele
    n_records = [
        subprocess.run(['bcftools', 'view', '-H', vcf], check=True, capture_output=True).stdout.count(b'\n')
        for vcf in (dataset_vcf(out), dataset_vcf(out, '_seqr'))
    ]
    assert (n_records[1] < n_records[0]) == bool(preferred)

    # the empty dataset fragments weren't uploaded, and nothing but small text files is left in the work directories
    fragment_dir = out / f'{PROJECT}-tmp' / 'genome' / 'nf-combine' / 'dataset_vcf' / vds_name(SGS, []) / 'fragments'
    assert sorted(path.name for path in fragment_dir.iterdir()) == [
        'part-00000-cccc.vcf.bgz', 'part-00000-cccc.vcf.bgz.tbi',
        'part-00002-cccc.vcf.bgz', 'part-00002-cccc.vcf.bgz.tbi',
    ]  # fmt: skip
    for task in task_names(tasks, 'SPLIT_DATASET_FRAGMENTS'):
        workdir = next(t for t in tasks if t['name'] == task)['hash']
        workdir = next((tmp_path / 'work').glob(f'{workdir}*'))
        assert not list(workdir.glob('*.vcf.gz*')) + list(workdir.glob('*.vcf.bgz*'))
        # at most one upload per dataset (none for a dataset with no records in the chunk), not one per fragment
        uploads = [line for line in (workdir / 'calls.log').read_text().splitlines() if '/fragments/' in line]
        assert len(uploads) <= 2, uploads
        assert len({line.split()[-1] for line in uploads}) == len(uploads)


def test_seqr_vcf_is_made_from_an_existing_dataset_vcf(run, tmp_path):
    out = tmp_path / 'results'
    touch(dataset_vcf(out))
    result, out, tasks = run('--seqr_vcf', PROJECT)
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'the ds VCF is already done' in result.stdout + result.stderr
    assert len(task_names(tasks, 'REHEADER_VCF')) == 1
    assert str(dataset_vcf(out, '_seqr')) in task_output(tmp_path, tasks, 'REHEADER_VCF')


def test_datasets_not_in_seqr_vcf_get_no_seqr_vcf(run, tmp_path):
    touch(dataset_vcf(tmp_path / 'results'))
    result, _out, tasks = run('--seqr_vcf', 'other')
    assert result.returncode == 0, result.stdout + result.stderr
    assert '--seqr_vcf names other, which has no SGs in the sample sheet' in result.stdout + result.stderr
    assert not task_names(tasks, 'REHEADER_VCF')


def test_an_existing_seqr_vcf_is_not_remade(run, tmp_path):
    out = tmp_path / 'results'
    touch(dataset_vcf(out))
    touch(Path(f'{dataset_vcf(out, "_seqr")}.tbi'))
    result, _out, tasks = run('--seqr_vcf', PROJECT)
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'the ds seqr VCF is already done' in result.stdout + result.stderr
    assert not task_names(tasks, 'REHEADER_VCF')


@pytest.mark.parametrize(
    ('participants', 'preferred', 'message'),
    [
        (['P1', 'P1', 'P3'], (), 'ds: participant P1 has several SGs: [CPG1, CPG2]: put one in --seqr_preferred_sgs'),
        (['P1', 'P1', 'P3'], ('CPG3',), 'ds: participant P1 has several SGs: [CPG1, CPG2]'),
        (
            ['P1', 'P1', 'P1'],
            ('CPG1,CPG3',),
            'ds: participant P1 has several SGs in --seqr_preferred_sgs: [CPG1, CPG3]',
        ),
        (['P1', '', 'P3'], (), 'ds: no participant ID for [CPG2]'),
    ],
)
def test_seqr_vcf_needs_one_participant_per_sg(run, sheet, participants, preferred, message):
    rows = read_tsv(sheet)
    for row, participant in zip(rows, participants, strict=True):
        row['participant'] = participant
    write_sheet(rows, str(sheet))

    preference = ('--seqr_preferred_sgs', *preferred) if preferred else ()
    result, _out, tasks = run('--seqr_vcf', PROJECT, *preference)
    assert result.returncode != 0
    assert message in result.stdout + result.stderr
    assert not task_names(tasks, 'COMBINE')

    # only the seqr_vcf datasets need participants
    result, _out, _tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr


def test_a_preferred_sg_alone_is_named_for_its_participant(run, sheet, tmp_path):
    """CPG1 and CPG2 are P1's, and CPG2 is preferred: the seqr VCF names it P1, and leaves CPG1 out."""
    rows = read_tsv(sheet)
    rows[0]['participant'] = rows[1]['participant'] = 'P1'
    write_sheet(rows, str(sheet))
    touch(dataset_vcf(tmp_path / 'results'))

    result, _out, tasks = run('--seqr_vcf', PROJECT, '--seqr_preferred_sgs', 'CPG2')
    assert result.returncode == 0, result.stdout + result.stderr
    assert "aren't the SGs of a participant with several" not in result.stdout + result.stderr
    assert task_output(tmp_path, tasks, 'REHEADER_VCF', 'sg_to_participant.txt') == 'CPG2\tP1\nCPG3\tCPG3-EXT\n'


@pytest.mark.parametrize(
    ('datasets', 'preferred'),
    [
        # CPG1 is P1's only SG
        ([PROJECT], 'CPG1'),
        # not in the sheet
        ([PROJECT], 'CPG9'),
        # P1's SGs, but ds isn't a seqr_vcf dataset
        (['other'], 'CPG1'),
    ],
)
def test_a_preferred_sg_that_picks_nothing_is_warned_about(run, sheet, tmp_path, datasets, preferred):
    rows = read_tsv(sheet)
    if datasets == ['other']:
        rows[0]['participant'] = rows[1]['participant'] = 'P1'
    write_sheet(rows, str(sheet))
    touch(dataset_vcf(tmp_path / 'results'))

    result, _out, _tasks = run('--seqr_vcf', ','.join(datasets), '--seqr_preferred_sgs', preferred)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (
        f"--seqr_preferred_sgs: [{preferred}] aren't the SGs of a participant with several in a --seqr_vcf dataset"
        in result.stdout + result.stderr
    )


def test_list_params_from_a_params_file(run, sheet, tmp_path):
    """
    cohorts, seqr_vcf and seqr_preferred_sgs as lists in a YAML params file (commented, as in
    production-pipelines-configuration), not comma-separated strings: each item is one ID, trimmed.
    """
    rows = read_tsv(sheet)
    rows[0]['participant'] = rows[1]['participant'] = 'P1'
    write_sheet(rows, str(sheet))
    touch(dataset_vcf(tmp_path / 'results'))
    params = tmp_path / 'params.yaml'
    params.write_text(
        'cohorts:\n  - COH1\n  - COH2\n'
        # a stray space, as once crept into a seqr_vcf list
        f"seqr_vcf:\n  - other\n  - '{PROJECT} '\n"
        'seqr_preferred_sgs:\n  # P1: keep CPG2, drop CPG1\n  - CPG2\n  - CPG9\n'
    )

    result, _out, tasks = run('-params-file', str(params), inputs=())
    assert result.returncode == 0, result.stdout + result.stderr
    assert '--seqr_vcf names other, which has no SGs in the sample sheet' in result.stdout + result.stderr
    assert "--seqr_preferred_sgs: [CPG9] aren't the SGs" in result.stdout + result.stderr
    assert task_output(tmp_path, tasks, 'REHEADER_VCF', 'sg_to_participant.txt') == 'CPG2\tP1\nCPG3\tCPG3-EXT\n'


def test_real_reheader_commands_as_rendered(run, sheet, tmp_path):
    """
    A real (not stub) run whose VDS and dataset VCF already exist, so it only reheaders (nothing is densified), with
    the tools replaced by fakes on PATH. gcloud and bcftools log each call; gcloud's copies make an empty destination.
    The submitter fails if called.
    """
    out = tmp_path / 'results'
    touch(vds_path(out) / 'variant_data' / '_SUCCESS')
    touch(dataset_vcf(out))
    log = 'echo "$(basename "$0") $*" >> calls.log'
    fakes = {
        'build_samplesheet.py': f'cp {sheet} {vds_name(SGS, [])}.tsv; touch base_vds.txt registered_vds.txt',
        'submit_hail.py': NO_DATAPROC,
        'gcloud': f'{log}\nif [[ $2 == cp ]]; then touch "$4"; fi',
        'bcftools': f"{log}\nif [[ $1 == query ]]; then printf '%s\\n' CPG1-EXT CPG2-EXT CPG3-EXT; fi",
    }
    config = install_fakes(tmp_path, fakes)

    result, out, tasks = run('-c', str(config), '--seqr_vcf', PROJECT, stub=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert not task_names(tasks, 'DENSIFY')

    seqr = str(dataset_vcf(out, '_seqr'))
    calls = [line.split() for line in task_output(tmp_path, tasks, 'REHEADER_VCF', 'calls.log').splitlines()]
    assert [call[:3] for call in calls] == [
        ['gcloud', 'storage', 'cp'],
        ['bcftools', 'reheader', '--samples'],
        ['bcftools', 'query', '-l'],
        ['bcftools', 'index', '--tbi'],
        ['gcloud', 'storage', 'cp'],
        ['gcloud', 'storage', 'cp'],
    ]
    assert calls[0][3] == str(dataset_vcf(out))
    assert calls[-2][4] == seqr
    assert calls[-1][4] == f'{seqr}.tbi'
    # nothing but the small text files is left in the work directory
    workdir = next(t for t in tasks if t['name'].startswith('REHEADER_VCF'))['hash']
    workdir = next((tmp_path / 'work').glob(f'{workdir}*'))
    assert not list(workdir.glob('*.vcf.bgz*'))
    assert task_output(tmp_path, tasks, 'REHEADER_VCF', 'sg_to_participant.txt') == (
        'CPG1\tCPG1-EXT\nCPG2\tCPG2-EXT\nCPG3\tCPG3-EXT\n'
    )
