"""Record the Pantry source revision at the start of a workflow invocation."""

from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
from uuid import uuid4


PANTRY_ROOT = Path(__file__).resolve().parents[2]


def _git(*args):
    try:
        result = subprocess.run(
            ['git', '--no-optional-locks', '-C', str(PANTRY_ROOT), *args],
            check=True,
            capture_output=True,
            text=True,
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        return None
    return result.stdout.rstrip('\n')


def record_run(stage):
    started_at = datetime.now(timezone.utc)
    commit = None
    dirty = None
    git_root = _git('rev-parse', '--show-toplevel')
    # A downloaded copy can sit inside an unrelated Git checkout.
    if git_root is not None and Path(git_root).resolve() == PANTRY_ROOT:
        commit = _git('rev-parse', '--verify', 'HEAD')
        status = _git('status', '--porcelain', '--untracked-files=no')
        if status is not None:
            dirty = bool(status)

    record = {
        'stage': stage,
        'started_at': started_at.isoformat(),
        'pantry_commit': commit,
        'pantry_dirty': dirty,
    }
    directory = Path(stage) / 'provenance'
    directory.mkdir(parents=True, exist_ok=True)
    name = f'{started_at:%Y%m%dT%H%M%S.%fZ}-{uuid4().hex}'
    temporary = directory / f'.{name}.tmp'
    try:
        temporary.write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
        temporary.replace(directory / f'{name}.json')
    finally:
        temporary.unlink(missing_ok=True)
