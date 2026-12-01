"""Short scene names; processing fingerprints remain inside NetCDF metadata."""

import json
from pathlib import Path
import re

import h5py
import numpy as np


ALIASES = Path(__file__).with_name('scene_filename_aliases.json')


def header_attribute(handle,name,default=None):
    value=handle.attrs.get(name,default)
    if isinstance(value,np.ndarray) and value.size==1:
        value=value.reshape(-1)[0]
    if isinstance(value,np.generic):
        value=value.item()
    return value.decode('utf-8') if isinstance(value,bytes) else value


def resolve_scene_path(path):
    path = Path(path).resolve()
    aliases = json.loads(ALIASES.read_text()).get('old_to_new', {}) if ALIASES.exists() else {}
    seen = set()
    while not path.exists() and str(path) in aliases:
        if str(path) in seen:
            raise ValueError('cyclic scene filename alias')
        seen.add(str(path))
        path = Path(aliases[str(path)])
    return path


def frame_id(dataset):
    frame = json.loads(dataset.manifest_record)['frame']
    if not re.fullmatch(r'\d{5}[A-H]', frame):
        raise ValueError('invalid EarthCARE frame identifier')
    return frame


def versioned_path(directory, prefix, identity, attribute='processing_digest'):
    """Reuse the same identity or reserve the next unused explicit version."""
    directory = Path(directory)
    versions = []
    for path in sorted(directory.glob(prefix + '_v*.nc')):
        match = re.fullmatch(re.escape(prefix) + r'_v(\d+)\.nc', path.name)
        if not match:
            continue
        versions.append(int(match[1]))
        try:
            with h5py.File(path,'r') as dataset:
                if header_attribute(dataset,attribute) == identity:
                    return path
        except (OSError, RuntimeError):
            pass
    return directory / f'{prefix}_v{max(versions, default=0) + 1:03d}.nc'


def figure_path(dataset, directory, suffix):
    return Path(directory) / f'{frame_id(dataset)}_{suffix}'
