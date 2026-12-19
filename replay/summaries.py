"""Selected definitions from the parent study, summaries.py."""

from pathlib import Path
import csv


def require(a):
    if len(a) != 1:
        raise ValueError(("unique row expected", len(a)))
    return a[0]


class Tables:
    def __init__(self, folder):
        self.folder = Path(folder)
        self.data = {}

    def __call__(self, name, **match):
        if name not in self.data:
            with (self.folder / (name + ".csv")).open(encoding="utf8") as f:
                self.data[name] = list(csv.DictReader(f))
        return [p for p in self.data[name] if all(p[k] == str(v) for k, v in match.items())]

    def one(self, name, **match):
        return require(self(name, **match))
