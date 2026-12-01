"""ERA5 hourly snowfall sampled at native EarthCARE profile locations/times."""

import json
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.collocate_era5_snowfall import FIELDS, REFERENCE, sample_profiles


CURRENT_REFERENCE = 'https://confluence.ecmwf.int/spaces/CKB/pages/85402030'


def required_sources(times, directory):
    from earthcare_snowfall.earthcare_atms_pipeline import fingerprint
    dates = pd.to_datetime(np.asarray(times)[np.isfinite(times)], unit='s').ceil('h')
    paths = []
    for day in sorted(set(dates.strftime('%Y/%m/%d'))):
        found = sorted((Path(directory) / day).glob('era5_combined_*.nc'))
        if len(found) != 1:
            raise ValueError(f'expected one combined ERA5 file for {day}; found {len(found)}')
        paths.append(found[0].resolve())
    return [dict(path=str(path), **fingerprint(path)) for path in paths]


def sample_scene(dataset, directory):
    from earthcare_snowfall.earthcare_atms_pipeline import decoded, seconds, valid_geo
    acm = dataset.groups['ACM_CAP_2B']
    times = seconds(acm['time'])
    lat, lon = decoded(acm['latitude']), decoded(acm['longitude'])
    good = valid_geo(lat, lon, times)
    n = len(times)
    table = pd.DataFrame(dict(earthcare_profile=np.arange(n)[good],
        earthcare_file=np.repeat('saved_scene', int(good.sum())),
        matched=np.asarray(dataset.groups['MATCH']['status'][:])[good] == 0,
        earthcare_time=pd.to_datetime(times[good], unit='s'),
        earthcare_latitude=lat[good], earthcare_longitude=lon[good]))
    sources = required_sources(times[good], directory)
    sampled = sample_profiles(table, Path(directory), matched_only=False) if good.any() else pd.DataFrame()
    indices = sampled.earthcare_profile.to_numpy(dtype=int) if good.any() else np.array([], dtype=int)
    arrays = {'sampling_status': np.where(good, 0, 1).astype('i1')}
    units = {}
    def field(name, column, unit, scale=1):
        values = np.full(n, np.nan)
        if good.any():
            values[indices] = sampled[column].to_numpy(dtype=float) * scale
        arrays[name], units[name] = values, unit
    for name, column, unit in (
            ('grid_latitude', 'era5_latitude', 'degrees_north'),
            ('grid_longitude', 'era5_longitude', 'degrees_east'),
            ('grid_distance_km', 'era5_distance_km', 'km'),
            ('interval_duration_hours', 'era5_interval_duration_hours', 'h')):
        field(name, column, unit)
    for name, column in (('midpoint_minus_cpr_seconds', 'era5_midpoint_minus_earthcare_minutes'),
                          ('end_minus_cpr_seconds', 'era5_end_minus_earthcare_minutes')):
        field(name, column, 's', 60)
        arrays['absolute_' + name] = np.abs(arrays[name])
        units['absolute_' + name] = 's'
    for name in ('start', 'end'):
        values = np.full(n, np.nan)
        if good.any():
            values[indices] = sampled['era5_interval_' + name + '_utc'].astype('int64').to_numpy() / 1e9
        arrays['interval_' + name + '_utc'] = values
        units['interval_' + name + '_utc'] = 'seconds since 1970-01-01 00:00:00 UTC'
    for name, column in (('latitude_index', 'era5_latitude_index'),
                          ('longitude_index', 'era5_longitude_index'),
                          ('valid_time_index', 'era5_time_index')):
        values = np.full(n, -1, dtype='i4')
        if good.any():
            values[indices] = sampled[column].to_numpy(dtype=int)
        arrays[name] = values
    arrays['source_file_index'] = np.full(n, -1, dtype='i4')
    source_metadata = []
    for index, source in enumerate(sources):
        path = Path(source['path'])
        if good.any():
            belongs = sampled.era5_file.map(lambda value: Path(value).resolve() == path).to_numpy()
            arrays['source_file_index'][indices[belongs]] = index
        with netCDF4.Dataset(path) as original:
            source_metadata.append(dict(**source, snowfall_attributes={name: {
                key: str(original[name].getncattr(key)) for key in original[name].ncattrs()}
                for name in FIELDS}))
    for name in FIELDS:
        field(name + '_accumulation_m', 'era5_' + name + '_accumulation_m', 'm')
        field(name + '_mm_hr', 'era5_' + name + '_mm_hr', 'mm h-1')
        raw = arrays[name + '_accumulation_m']
        arrays[name + '_negative'] = np.where(np.isfinite(raw), (raw < 0).astype('i1'), -1).astype('i1')
        version = np.full(n, '', dtype=object)
        if good.any() and 'era5_' + name + '_expver' in sampled:
            version[indices] = sampled['era5_' + name + '_expver'].fillna('').astype(str)
        arrays[name + '_expver'] = version
    for name in ('csf_plus_lsf', 'sf_minus_components'):
        field(name + '_mm_hr', 'era5_' + name + '_mm_hr', 'mm h-1')
    audit = dict(sources=source_metadata, profile_count=n, sampled_profiles=int(good.sum()),
                 sampled_unmatched_profiles=int((good & (dataset.groups['MATCH']['status'][:] != 0)).sum()),
                 reference_time='individual EarthCARE observation time; all valid profiles, no ATMS/CPR quality screening',
                 spatial_method='nearest great-circle ERA5 grid center; WGS84 center distance recorded; no interpolation or footprint averaging',
                 temporal_method='hour containing observation: (interval start, interval end]; exact-hour boundary belongs to ending hour',
                 conversion='metres water equivalent * 1000 / interval duration in hours; hourly-mean rate, not instantaneous',
                 time_offset_sign='ERA5 midpoint/endpoint minus EarthCARE time; seconds',
                 missing='native fills remain missing; negative accumulations retained and flagged, excluded from rates; valid zeros preserved',
                 documentation=[CURRENT_REFERENCE, REFERENCE],
                 temporal_assumption='Hourly HRES CDS ERA5 single-level accumulations verified against file metadata and ECMWF documentation; no adjacent-hour differencing or ERA5-Land rules',
                 noaa_window='CPR-ATMS time/distance eligibility is not applied to ERA5; source intervals and offsets are retained')
    return arrays, units, audit


def add_group(dataset, directory, expected_sources=None):
    arrays, units, audit = sample_scene(dataset, directory)
    if expected_sources is not None:
        actual = [{key: value for key, value in row.items() if key != 'snowfall_attributes'} for row in audit['sources']]
        if actual != expected_sources:
            raise ValueError('ERA5 sources changed during scene construction')
    group = dataset.createGroup('ERA5')
    group.createDimension('profile', audit['profile_count'])
    group.audit_json = json.dumps(audit, sort_keys=True)
    group.description = 'Hourly ERA5 surface snowfall accumulations and rates at individual CPR reference locations; not vertical snowfall'
    for name, values in arrays.items():
        if values.dtype == object:
            variable = group.createVariable(name, str, ('profile',))
        else:
            kwargs = {'fill_value': np.nan} if values.dtype.kind == 'f' else {}
            variable = group.createVariable(name, values.dtype, ('profile',), zlib=True, complevel=2, **kwargs)
        if name in units:
            variable.units = units[name]
        if name in ('interval_start_utc', 'interval_end_utc'):
            variable.calendar = 'proleptic_gregorian'
        if name.endswith('_index'):
            variable.unavailable_value = -1
        if name.endswith('_negative'):
            variable.flag_values = np.array([-1, 0, 1], dtype='i1')
            variable.flag_meanings = 'missing nonnegative negative'
        if name == 'sampling_status':
            variable.flag_values = np.array([0, 1], dtype='i1')
            variable.flag_meanings = 'grid_and_interval_sampled invalid_reference_coordinates_or_time'
        variable[:] = values
    return audit


def verify_group(dataset, direct_source_checks=False):
    from earthcare_snowfall.earthcare_atms_pipeline import decoded, seconds, valid_geo
    group, acm = dataset.groups['ERA5'], dataset.groups['ACM_CAP_2B']
    audit = json.loads(group.audit_json)
    times = seconds(acm['time'])
    lat, lon = decoded(acm['latitude']), decoded(acm['longitude'])
    good = valid_geo(lat, lon, times)
    np.testing.assert_array_equal(group['sampling_status'][:], np.where(good, 0, 1))
    for variable in group.variables.values():
        if variable.dimensions != ('profile',) or variable.shape != times.shape:
            raise ValueError('ERA5 does not preserve the native profile count')
    start, end = decoded(group['interval_start_utc']), decoded(group['interval_end_utc'])
    if not np.all((start[good] < times[good]) & (times[good] <= end[good])):
        raise ValueError('ERA5 accumulation interval does not contain its CPR observation')
    np.testing.assert_array_equal(end[good] - start[good], np.full(int(good.sum()), 3600))
    np.testing.assert_array_equal(decoded(group['interval_duration_hours'])[good], np.ones(int(good.sum())))
    np.testing.assert_allclose(decoded(group['end_minus_cpr_seconds'])[good], end[good] - times[good], atol=2e-6, rtol=0)
    np.testing.assert_allclose(decoded(group['midpoint_minus_cpr_seconds'])[good], end[good] - 1800 - times[good], atol=2e-6, rtol=0)
    for name in ('end_minus_cpr_seconds', 'midpoint_minus_cpr_seconds'):
        np.testing.assert_array_equal(decoded(group['absolute_' + name]), np.abs(decoded(group[name])))
    if not np.isnan(end[~good]).all() or not np.isnan(start[~good]).all():
        raise ValueError('invalid reference profiles have nonmissing ERA5 intervals')
    source_indices = np.asarray(group['source_file_index'][:])
    if np.any((source_indices[good] < 0) | (source_indices[good] >= len(audit['sources']))):
        raise ValueError('invalid ERA5 provenance index')
    summary = dict(profiles=len(times), sampled=int(good.sum()),
                   noaa_matched=int((dataset.groups['MATCH']['status'][:] == 0).sum()))
    for name in FIELDS:
        if group[name + '_accumulation_m'].units != 'm' or group[name + '_mm_hr'].units != 'mm h-1':
            raise ValueError('unexpected ERA5 accumulation/rate units')
        raw, rate = decoded(group[name + '_accumulation_m']), decoded(group[name + '_mm_hr'])
        np.testing.assert_allclose(rate, np.where(raw >= 0, raw * 1000, np.nan), rtol=0, atol=0, equal_nan=True)
        np.testing.assert_array_equal(group[name + '_negative'][:], np.where(np.isfinite(raw), raw < 0, -1))
        summary[name] = dict(valid=int(np.isfinite(rate).sum()), zero=int((rate == 0).sum()),
                             negative=int((np.isfinite(raw) & (raw < 0)).sum()))
    components = decoded(group['csf_mm_hr']) + decoded(group['lsf_mm_hr'])
    difference = decoded(group['sf_mm_hr']) - components
    np.testing.assert_allclose(decoded(group['csf_plus_lsf_mm_hr']), components, rtol=0, atol=0, equal_nan=True)
    np.testing.assert_allclose(decoded(group['sf_minus_components_mm_hr']), difference, rtol=0, atol=0, equal_nan=True)
    finite = np.isfinite(difference)
    summary['sf_vs_components'] = dict(compared=int(finite.sum()),
        max_absolute_difference_mm_hr=float(np.abs(difference[finite]).max()) if finite.any() else None,
        close=int(np.isclose(decoded(group['sf_mm_hr'])[finite], components[finite], rtol=1e-4, atol=1e-6).sum()))
    distances = decoded(group['grid_distance_km'])[good]
    from earthcare_snowfall.collocate_era5_snowfall import GEOD
    _, _, expected_distance = GEOD.inv(lon[good], lat[good], decoded(group['grid_longitude'])[good], decoded(group['grid_latitude'])[good])
    np.testing.assert_allclose(distances, expected_distance / 1000, atol=1e-9, rtol=0)
    summary['max_grid_distance_km'] = float(distances.max()) if len(distances) else None
    summary['direct_source_profiles_checked'] = 0
    if direct_source_checks and good.any():
        # Independent scalar read-back across the track, not another sampler call.
        chosen = np.flatnonzero(good)[np.unique(np.linspace(0, int(good.sum()) - 1, min(16, int(good.sum()))).astype(int))]
        for source_index in np.unique(source_indices[chosen]):
            source = audit['sources'][int(source_index)]
            with netCDF4.Dataset(source['path']) as original:
                for i in chosen[source_indices[chosen] == source_index]:
                    iy, ix, it = [int(group[key][i]) for key in ('latitude_index', 'longitude_index', 'valid_time_index')]
                    for name in FIELDS:
                        value = np.ma.asarray(original[name][it, iy, ix], dtype=float).filled(np.nan).item()
                        if value == getattr(original[name], 'GRIB_missingValue', None):
                            value = np.nan
                        np.testing.assert_allclose(decoded(group[name + '_accumulation_m'])[i], value, rtol=0, atol=0, equal_nan=True)
                    np.testing.assert_allclose(group['grid_latitude'][i], original['latitude'][iy], atol=0, rtol=0)
                    np.testing.assert_allclose(group['grid_longitude'][i], (original['longitude'][ix] + 180) % 360 - 180, atol=0, rtol=0)
        summary['direct_source_profiles_checked'] = len(chosen)
    return summary
