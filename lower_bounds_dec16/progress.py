"""Private, optional progress journal for independent full-proof jobs.

The journal is only for the reviewer who produced it. A digest detects accidental
changes. It cannot authenticate someone else's work. No journals ship in this ZIP.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import tempfile

import setup_check


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':')).encode('ascii')


class Progress:
    def __init__(self, args, jobs):
        setup_check.integrity()
        manifest = (setup_check.ROOT / 'SHA256SUMS').read_bytes()
        # The exact data, program, requested endpoints and mode determine the work.
        scope = dict(manifest=sha256(manifest).hexdigest(), table=args.replay,
                     cases=sorted(set(args.case or ())), prior=args.after_standalone,
                     ids=sorted(jobs))
        self.key = sha256(encode(scope)).hexdigest()
        self.valid = set(jobs)
        base = Path(os.environ.get('LOCALAPPDATA') or Path.home())
        self.folder = base / '.squaremath-817'
        self.folder.mkdir(mode=0o700, parents=True, exist_ok=True)
        self.path = self.folder / (self.key + '.json')
        self.done = set()
        print('Local progress file', self.path, flush=True)
        if self.path.exists():
            try:
                saved = json.loads(self.path.read_bytes())
                body = saved['body']
                if (body['key'] != self.key or sha256(encode(body)).hexdigest() != saved['digest']
                    or not isinstance(body['done'], list) or not set(body['done']) <= self.valid
                    or sorted(set(body['done'])) != body['done']):
                    raise ValueError('Mismatch in saved progress')
                self.done = set(body['done'])
            except (ValueError, KeyError, TypeError, OSError) as exc:
                raise SystemExit('Cannot read saved progress. Use the fresh command without '
                                 '--resume or move aside the file named above. ' + str(exc))
            print('Resuming from', len(self.done), 'previously completed local checks.', flush=True)

    def passed(self, proof):
        if proof not in self.valid or proof in self.done:
            raise ValueError('Unexpected proof identifier')
        self.done.add(proof)
        body = dict(key=self.key, done=sorted(self.done))
        record = dict(body=body, digest=sha256(encode(body)).hexdigest())
        # Only the parent process writes. Keep the last complete journal on interruption.
        with tempfile.NamedTemporaryFile(dir=self.folder, delete=False) as f:
            tmp = Path(f.name)
            f.write(encode(record))
            f.flush()
            os.fsync(f.fileno())
        tmp.replace(self.path)

    def complete(self):
        if self.done != self.valid:
            raise ValueError('Unfinished review')
        self.path.unlink(missing_ok=True)
