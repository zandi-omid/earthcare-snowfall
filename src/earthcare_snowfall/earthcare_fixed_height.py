"""Provisional point extraction at fixed AGL heights, not a layer average."""

import json

import numpy as np

from earthcare_snowfall.inspect_ac_tc import parse_definition


DEFAULTS = dict(target_heights_m=[500.0, 1000.0], tolerance_m=60.0,
                acm_quality_codes=[0], ac_tc_quality_codes=None,
                classification_codes=None)
DATUM_REFERENCE = "papers/AC-TC_PDD_v11.6.pdf, section 6 coordinate table and ScienceData CDL"


def options(configuration=None):
    result = {**DEFAULTS, **(configuration or {})}
    if set(result) - set(DEFAULTS):
        raise ValueError("unknown fixed-height configuration fields")
    targets = np.asarray(result['target_heights_m'], dtype=float)
    if targets.ndim != 1 or not len(targets) or not np.all(np.isfinite(targets)) or np.any(targets <= 0):
        raise ValueError("target heights must be finite and positive")
    if len(np.unique(targets)) != len(targets):
        raise ValueError("target heights must be distinct")
    if not np.isfinite(result['tolerance_m']) or result['tolerance_m'] < 0:
        raise ValueError("height tolerance must be finite and nonnegative")
    for key in ('acm_quality_codes', 'ac_tc_quality_codes', 'classification_codes'):
        codes = result[key]
        if codes is not None and (not isinstance(codes, (list, tuple)) or not codes
                                  or any(not isinstance(code, int) for code in codes)):
            raise ValueError(f"{key} must be a nonempty integer list or null")
    return result


def nearest_bins(agl, targets, tolerance):
    """Select by geometry only; ties retain the first native bin index."""
    agl = np.asarray(agl, dtype=float)
    if agl.ndim != 2 or agl.shape[1] == 0:
        raise ValueError("height grid must have profile and nonempty bin dimensions")
    distance = np.abs(agl[:, :, None] - np.asarray(targets)[None, None, :])
    index = np.argmin(np.where(np.isfinite(distance), distance, np.inf), axis=1)
    present = np.isfinite(agl).any(axis=1)[:, None]
    index = np.where(present, index, -1)
    height = np.take_along_axis(agl, np.maximum(index, 0), axis=1)
    height = np.where(index >= 0, height, np.nan)
    difference = height - np.asarray(targets)[None, :]
    valid = (index >= 0) & (height >= 0) & (np.abs(difference) <= tolerance)
    return index, height, difference, valid


def verified_agl(acm, tc):
    """Transfer explicit native AC-TC datum definitions only after exact alignment."""
    from earthcare_snowfall.earthcare_atms_pipeline import decoded, seconds
    audit = dict(verified=False, reference=DATUM_REFERENCE,
                 version_caveat="PDD 11.60 versus recorded source processor versions; inspected files are 11.50/BC; actual file definitions take precedence",
                 geoid_offset="not applied: both coordinates use the same WGS84 ellipsoid; sign not inferred")
    for name in ('height', 'elevation'):
        if name not in acm.variables or name not in tc.variables:
            return None, {**audit, 'reason': f'missing_coordinate_{name}'}
        if getattr(acm[name], 'units', '') != 'm' or getattr(tc[name], 'units', '') != 'm':
            return None, {**audit, 'reason': f'unverified_coordinate_units_{name}'}
        definition = str(getattr(tc[name], 'definition', '')).lower()
        if 'above wgs84 ellipsoid' not in definition:
            return None, {**audit, 'reason': f'unverified_datum_{name}'}
        audit[name + '_definition'] = getattr(tc[name], 'definition')
        if acm[name].dimensions != tc[name].dimensions:
            return None, {**audit, 'reason': f'incompatible_coordinate_dimensions_{name}'}
        if not np.array_equal(decoded(acm[name]), decoded(tc[name]), equal_nan=True):
            return None, {**audit, 'reason': f'incompatible_coordinate_values_{name}'}
    for name in ('time', 'latitude', 'longitude'):
        if name not in acm.variables or name not in tc.variables:
            return None, {**audit, 'reason': f'missing_alignment_coordinate_{name}'}
        read = seconds if name == 'time' else decoded
        if not np.array_equal(read(acm[name]), read(tc[name]), equal_nan=True):
            return None, {**audit, 'reason': f'incompatible_alignment_{name}'}
    height, elevation = decoded(acm['height']), decoded(acm['elevation'])
    if height.ndim != 2 or elevation.shape != (height.shape[0],):
        return None, {**audit, 'reason': 'unsupported_vertical_grid'}
    return height - elevation[:, None], {**audit, 'verified': True,
        'reason': 'verified_native_ac_tc_definitions_and_exact_acm_coordinate_agreement',
        'formula': 'ACM_CAP_2B.height - ACM_CAP_2B.elevation'}


def sample(values, index):
    values = np.asarray(values, dtype=float)
    if values.ndim == 1:
        return np.broadcast_to(values[:, None], index.shape).copy()
    elif values.ndim == 2:
        result = np.take_along_axis(values, np.maximum(index, 0), axis=1)
    else:
        raise ValueError("unsupported selected-variable dimensions")
    return np.where(index >= 0, result, np.nan)


def defined_codes(values, definitions):
    return np.isfinite(values) & np.isin(values, list(definitions))


def screen_samples(fields, attributes, configuration=None):
    """Shared retrieval/classification rules for samples and vertical means."""
    config = options(configuration)
    flux = fields['ice_mass_flux']
    shape = flux.shape
    unit_ok = attributes['ice_mass_flux'].get('units', '') == 'kg m-2 s-1'
    finite_flux = np.isfinite(flux) & (flux >= 0)
    native_rate = np.where(finite_flux & unit_ok, flux * 3600, np.nan)
    quality = fields['acm_quality_code']
    acm_defs = parse_definition(attributes['acm_quality_code'].get('definition'))
    class_defs = parse_definition(attributes['ac_tc_classification'].get('definition'))
    tc_defs = parse_definition(attributes['ac_tc_quality_code'].get('definition'))
    for key, definitions in (('acm_quality_codes', acm_defs), ('ac_tc_quality_codes', tc_defs),
                              ('classification_codes', class_defs)):
        if definitions and config[key] is not None and not set(config[key]).issubset(definitions):
            raise ValueError(f"configured {key} not defined in this file")
    retrieval = finite_flux & unit_ok
    retrieval_reason = np.full(shape, 'valid', dtype=object)
    retrieval_reason[~np.isfinite(flux)] = 'missing_flux'
    retrieval_reason[np.isfinite(flux) & (flux < 0)] = 'negative_flux'
    if not unit_ok:
        retrieval_reason[:] = 'unverified_flux_units'
    if config['acm_quality_codes'] is not None:
        accepted = defined_codes(quality, acm_defs) & np.isin(quality, config['acm_quality_codes'])
        retrieval_reason[finite_flux & unit_ok & ~accepted] = 'acm_quality_excluded_or_unresolved'
        retrieval &= accepted
    classes, confidence = fields['ac_tc_classification'], fields['ac_tc_quality_code']
    class_valid = defined_codes(classes, class_defs)
    class_reason = np.where(class_valid, 'valid', 'classification_missing_or_unresolved').astype(object)
    excluded = [code for code, meaning in class_defs.items()
                if any(word in meaning.lower() for word in ('clutter', 'unknown', 'ground', 'subsurface'))]
    obscured = [code for code, meaning in tc_defs.items()
                if any(word in meaning.lower() for word in ('extinguished', 'no data'))]
    rejected = np.isin(classes, excluded)
    class_valid &= ~rejected
    class_reason[rejected] = 'ground_unknown_or_clutter'
    confidence_ok = defined_codes(confidence, tc_defs) & ~np.isin(confidence, obscured)
    class_reason[class_valid & ~confidence_ok] = 'ac_tc_confidence_missing_obscured_or_unresolved'
    class_valid &= confidence_ok
    for key, values in (('classification_codes', classes), ('ac_tc_quality_codes', confidence)):
        if config[key] is not None:
            accepted = np.isin(values, config[key])
            class_reason[class_valid & ~accepted] = key + '_excluded'
            class_valid &= accepted
    class_reason[class_valid] = 'valid'
    return dict(native_snowfall_rate=native_rate, retrieval_valid=retrieval,
                retrieval_reason=retrieval_reason, classification_valid=class_valid,
                classification_reason=class_reason)


def extract(dataset, configuration=None):
    """Return native samples, independent masks, screened estimates and an audit."""
    from earthcare_snowfall.earthcare_atms_pipeline import decoded
    config = options(configuration)
    acm, tc = dataset.groups['ACM_CAP_2B'], dataset.groups['AC__TC__2B']
    agl, datum = verified_agl(acm, tc)
    height = decoded(acm['height'])
    n, bins = height.shape
    targets = np.asarray(config['target_heights_m'])
    if agl is None:
        agl = np.full(height.shape, np.nan)
    index, actual, deviation, geometry = nearest_bins(agl, targets, config['tolerance_m'])
    shape = index.shape
    fields = dict(selected_bin_index=index, selected_height_agl_m=actual,
                  height_difference_m=deviation, absolute_height_difference_m=np.abs(deviation))
    audit = dict(configuration=config, datum=datum, source_attributes={},
                 definition="Provisional user analysis definition: nearest bin to each fixed height; not advisor-prescribed, not a layer average or surface estimate",
                 tie_rule="first native bin index among exact geometric ties",
                 conversion="valid kg m-2 s-1 * 3600 = liquid-water-equivalent mm h-1; uncertainty in ln(flux) unchanged")
    metadata = dataset.groups.get('metadata')
    audit['processor_headers'] = {}
    if metadata is not None:
        for name in ('acm_header_json', 'ac_tc_header_json'):
            header = json.loads(getattr(metadata, name, '{}'))
            audit['processor_headers'][name] = {key: value for key, value in header.items()
                                                if 'processor' in key.lower()}
    audit['source_baseline'] = json.loads(getattr(dataset, 'manifest_record', '{}')).get('baseline', 'unavailable')
    for group, name, out in ((acm, 'ice_mass_flux', 'ice_mass_flux'),
                              (acm, 'ice_mass_flux_error', 'ice_mass_flux_error'),
                              (acm, 'quality_status', 'acm_quality_code'),
                              (tc, 'synergetic_target_classification', 'ac_tc_classification'),
                              (tc, 'quality_status', 'ac_tc_quality_code')):
        variable = group.variables.get(name)
        if variable is None:
            fields[out] = np.full(shape, np.nan)
            audit['source_attributes'][out] = {'unavailable': True}
        else:
            if variable.dimensions not in (('profile',), ('profile', 'bin')):
                raise ValueError(f"unexpected dimensions for {name}: {variable.dimensions}")
            if variable.shape not in ((n,), (n, bins)):
                raise ValueError(f"incompatible shape for {name}")
            fields[out] = sample(decoded(variable), index)
            audit['source_attributes'][out] = {key: str(variable.getncattr(key)) for key in variable.ncattrs()}
    temperature = acm.variables.get('temperature')
    temperature_units_verified = temperature is not None and getattr(temperature, 'units', '') == 'K'
    if temperature is not None and (temperature.dimensions != ('profile', 'bin') or temperature.shape != (n, bins)):
        raise ValueError('temperature must share the native profile/bin grid')
    values = sample(decoded(temperature), index) if temperature_units_verified else np.full(shape, np.nan)
    fields['temperature_at_selected_bin_k'] = values
    fields['temperature_at_selected_bin_c'] = values - 273.15
    audit['source_attributes']['temperature_at_selected_bin_k'] = (
        {key: str(temperature.getncattr(key)) for key in temperature.ncattrs()}
        if temperature is not None else {'unavailable': True})
    audit['source_attributes']['temperature_at_selected_bin_c'] = dict(
        units='degree_Celsius', long_name='Auxiliary air temperature at selected native bin',
        definition='temperature_at_selected_bin_k - 273.15; not radar-measured temperature or 2 m temperature')
    audit['temperature'] = dict(source_variable='ACM_CAP_2B/temperature',
        units_verified=temperature_units_verified,
        sampling='same native bin index as selected ice mass flux; geometry first; no vertical interpolation',
        validity='temperature retained independently of snowfall validity; check geometry_valid for target-height use',
        missing='missing or unverified Kelvin units yield missing temperature, not zero; snowfall validity unchanged')
    flux = fields['ice_mass_flux']
    screening = screen_samples(fields, audit['source_attributes'], config)
    fields['native_snowfall_rate'] = screening['native_snowfall_rate']
    retrieval, retrieval_reason = screening['retrieval_valid'], screening['retrieval_reason']
    class_valid, class_reason = screening['classification_valid'], screening['classification_reason']
    geometry_reason = np.full(shape, 'valid', dtype=object)
    geometry_reason[(index >= 0) & ~geometry] = 'outside_target_tolerance_or_below_ground'
    geometry_reason[index < 0] = 'no_finite_height_or_terrain'
    if not datum['verified']:
        geometry_reason[:] = 'datum_unverified'
    valid = geometry & retrieval & class_valid
    reason = np.full(shape, 'valid', dtype=object)
    for p in range(n):
        for t in range(len(targets)):
            reasons = [str(value[p, t]) for mask, value in ((geometry, geometry_reason),
                       (retrieval, retrieval_reason), (class_valid, class_reason)) if not mask[p, t]]
            reason[p, t] = ';'.join(reasons) or 'valid'
    fields.update(geometry_valid=geometry.astype('i1'), retrieval_valid=retrieval.astype('i1'),
                  classification_valid=class_valid.astype('i1'), validity_status=valid.astype('i1'),
                  geometry_reason=geometry_reason, retrieval_reason=retrieval_reason,
                  classification_reason=class_reason, validity_reason=reason,
                  snowfall_rate=np.where(valid, fields['native_snowfall_rate'], np.nan))
    delta = np.abs(np.diff(height, axis=1))
    finite = delta[np.isfinite(delta)]
    audit['vertical_spacing_m_min_median_max'] = np.percentile(finite, [0, 50, 100]).tolist() if finite.size else []
    audit['counts'] = {str(target): {'valid': int(valid[:, t].sum()),
        'valid_zero': int((valid[:, t] & (flux[:, t] == 0)).sum()),
        'geometry_valid': int(geometry[:, t].sum()),
        'reasons': dict(zip(*[v.tolist() for v in np.unique(reason[:, t].astype(str), return_counts=True)]))}
        for t, target in enumerate(targets)}
    audit['selected_code_counts'] = {}
    for name in ('acm_quality_code', 'ac_tc_classification', 'ac_tc_quality_code'):
        audit['selected_code_counts'][name] = {}
        for t, target in enumerate(targets):
            values = fields[name][:, t]
            subsets = {'before_filtering': np.isfinite(values), 'after_filtering': valid[:, t] & np.isfinite(values)}
            audit['selected_code_counts'][name][str(target)] = {
                subset: {str(code): int(count) for code, count in zip(*np.unique(values[mask], return_counts=True))}
                for subset, mask in subsets.items()}
            audit['selected_code_counts'][name][str(target)]['missing_before_filtering'] = int((~np.isfinite(values)).sum())
    return fields, audit


def write_group(dataset, fields, audit):
    group = dataset.createGroup('ANALYSIS_FIXED_HEIGHT')
    group.createDimension('profile', len(fields['selected_bin_index']))
    group.createDimension('target', len(audit['configuration']['target_heights_m']))
    group.audit_json = json.dumps(audit, sort_keys=True)
    group.definition = audit['definition']
    variable = group.createVariable('target_height_agl_m', 'f8', ('target',))
    variable.units = 'm'
    variable[:] = audit['configuration']['target_heights_m']
    for name, values in fields.items():
        if values.dtype == object:
            variable = group.createVariable(name, str, ('profile', 'target'))
        else:
            kwargs = {'fill_value': np.nan} if values.dtype.kind == 'f' else {}
            variable = group.createVariable(name, values.dtype, ('profile', 'target'), zlib=True, complevel=2, **kwargs)
        if name.endswith('_m'):
            variable.units = 'm'
        elif name in ('snowfall_rate', 'native_snowfall_rate'):
            variable.units = 'mm h-1'
        elif name in ('temperature_at_selected_bin_k', 'temperature_at_selected_bin_c'):
            variable.units = 'K' if name.endswith('_k') else 'degree_Celsius'
            variable.long_name = audit['source_attributes'][name].get('long_name', name)
            variable.source_variable = 'ACM_CAP_2B/temperature'
            variable.sampling = 'same native bin as selected ice mass flux; not 2 m temperature'
        elif name in ('ice_mass_flux', 'ice_mass_flux_error'):
            variable.units = audit['source_attributes'][name].get('units', 'unavailable')
            variable.long_name = audit['source_attributes'][name].get('long_name', name)
        for attribute in ('definition', 'long_definition'):
            if attribute in audit['source_attributes'].get(name, {}):
                variable.setncattr(attribute, audit['source_attributes'][name][attribute])
        if name.endswith('_valid') or name == 'validity_status':
            variable.flag_values = np.array([0, 1], dtype='i1')
            variable.flag_meanings = 'unavailable_or_rejected valid'
        if name == 'selected_bin_index':
            variable.unavailable_value = -1
        variable[:] = values
    return group


def verify_group(dataset):
    from earthcare_snowfall.earthcare_atms_pipeline import decoded
    group = dataset.groups['ANALYSIS_FIXED_HEIGHT']
    audit = json.loads(group.audit_json)
    expected, expected_audit = extract(dataset, audit['configuration'])
    if expected_audit != audit:
        raise ValueError('fixed-height audit disagrees with source variables')
    np.testing.assert_array_equal(group['target_height_agl_m'][:], audit['configuration']['target_heights_m'])
    for name, values in expected.items():
        actual = group[name][:] if values.dtype == object else decoded(group[name])
        np.testing.assert_array_equal(actual, values)
