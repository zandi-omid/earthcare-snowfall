"""Exploratory thickness-weighted vertical SFR means; never surface estimates."""

import numpy as np

from earthcare_snowfall.earthcare_fixed_height import options, screen_samples, verified_agl


def weighted_means(agl, rates, valid, minimum_coverage=0.0):
    """Average usable native cells intersecting the above-ground domains."""
    if not np.isfinite(minimum_coverage) or not 0 <= minimum_coverage <= 1:
        raise ValueError('minimum mean coverage must be between 0 and 1')
    agl, rates, valid = np.asarray(agl), np.asarray(rates), np.asarray(valid, dtype=bool)
    if agl.ndim != 2 or agl.shape[1] < 2 or rates.shape != agl.shape or valid.shape != agl.shape:
        raise ValueError('means require matching profile/bin arrays and at least two vertical bins')
    delta = np.diff(agl, axis=1)
    grid_ok = np.isfinite(agl).all(axis=1) & ((delta > 0).all(axis=1) | (delta < 0).all(axis=1))
    edges = np.empty((len(agl), agl.shape[1] + 1))
    edges[:, 1:-1] = (agl[:, :-1] + agl[:, 1:]) / 2
    edges[:, 0] = agl[:, 0] - delta[:, 0] / 2
    edges[:, -1] = agl[:, -1] + delta[:, -1] / 2
    lower, upper = np.minimum(edges[:, :-1], edges[:, 1:]), np.maximum(edges[:, :-1], edges[:, 1:])
    top = np.maximum(np.max(np.where(np.isfinite(edges), edges, 0), axis=1), 0)
    results = {}
    for name, domain_top in (('column', top), ('below_1000m', np.full(len(agl), 1000.))):
        weights = np.maximum(0, np.minimum(upper, domain_top[:, None]) - np.maximum(lower, 0))
        geometry = grid_ok[:, None] & np.isfinite(weights) & (agl >= 0) & (agl <= domain_top[:, None])
        weights = np.where(geometry, weights, 0)
        usable = valid & np.isfinite(rates) & (rates >= 0) & (weights > 0)
        accepted_weights = np.where(usable, weights, 0)
        thickness = accepted_weights.sum(axis=1)
        coverage = np.divide(thickness, domain_top, out=np.zeros(len(agl)), where=domain_top > 0)
        count = usable.sum(axis=1)
        available_mean = np.divide((np.where(usable, rates, 0) * accepted_weights).sum(axis=1),
                                   thickness, out=np.full(len(agl), np.nan), where=thickness > 0)
        accepted = grid_ok & (thickness > 0) & (coverage >= minimum_coverage)
        reason = np.full(len(agl), 'valid_available_bin_mean', dtype=object)
        reason[coverage < minimum_coverage] = 'insufficient_valid_thickness_coverage'
        reason[thickness <= 0] = 'no_valid_bins'
        reason[~grid_ok] = 'invalid_or_missing_height_grid'
        for key, values in dict(mean_sfr=np.where(accepted, available_mean, np.nan),
                                available_bin_mean_sfr=available_mean,
                                valid_thickness_m=thickness, domain_top_agl_m=domain_top,
                                valid_thickness_fraction=coverage, valid_bin_count=count,
                                valid_zero_bin_count=(usable & (rates == 0)).sum(axis=1),
                                validity_reason=reason).items():
            results[name + '_' + key] = values
    return results


def extract_vertical_means(dataset, configuration=None, minimum_coverage=0.0):
    from earthcare_snowfall.earthcare_atms_pipeline import decoded
    config = options(configuration)
    acm, tc = dataset.groups['ACM_CAP_2B'], dataset.groups['AC__TC__2B']
    agl, datum = verified_agl(acm, tc)
    shape = acm['height'].shape
    if agl is None:
        agl = np.full(shape, np.nan)
    samples, attributes = {}, {}
    for group, name, key in ((acm, 'ice_mass_flux', 'ice_mass_flux'),
                            (acm, 'quality_status', 'acm_quality_code'),
                            (tc, 'synergetic_target_classification', 'ac_tc_classification'),
                            (tc, 'quality_status', 'ac_tc_quality_code')):
        variable = group.variables.get(name)
        if variable is None:
            samples[key] = np.full(shape, np.nan)
            attributes[key] = {'unavailable': True}
            continue
        if variable.dimensions == ('profile',) and variable.shape == (shape[0],):
            samples[key] = np.broadcast_to(decoded(variable)[:, None], shape)
        elif variable.dimensions == ('profile', 'bin') and variable.shape == shape:
            samples[key] = decoded(variable)
        else:
            raise ValueError(f'incompatible native dimensions for {name}')
        attributes[key] = {attribute: str(variable.getncattr(attribute)) for attribute in variable.ncattrs()}
    screening = screen_samples(samples, attributes, config)
    valid = screening['retrieval_valid'] & screening['classification_valid']
    fields = weighted_means(agl, screening['native_snowfall_rate'], valid, minimum_coverage)
    if not datum['verified']:
        for name in ('column', 'below_1000m'):
            fields[name + '_validity_reason'][:] = 'datum_unverified'
    audit = dict(datum=datum, configuration=config, minimum_valid_thickness_fraction=minimum_coverage,
                 source_attributes=attributes,
                 method='sum(valid SFR * intersecting native cell thickness) / sum(valid cell thickness)',
                 bounds='Cell boundaries inferred from neighboring native height-center midpoints; end cells extend by half their adjacent spacing; no values interpolated',
                 domains='Above-ground native column to its uppermost cell boundary; separately centers within 0-1000 m AGL with thickness clipped to those bounds; outside-layer centers excluded',
                 missing='Unavailable bins omitted from numerator and denominator, never replaced with zero; valid zeros contribute to denominator',
                 interpretation='Exploratory available-bin vertical averages, not surface snowfall, precipitation totals, or ATMS-equivalent retrievals',
                 plotting='Matched profiles only; threshold 0.01 mm/hr applied AFTER averaging, solely for log display')
    audit['counts'] = {name: dict(
        available=int(np.isfinite(fields[name + '_mean_sfr']).sum()),
        valid_zero=int((fields[name + '_mean_sfr'] == 0).sum()),
        partial_coverage=int(((fields[name + '_valid_thickness_fraction'] > 0) &
                              (fields[name + '_valid_thickness_fraction'] < 1 - 1e-8)).sum()))
        for name in ('column', 'below_1000m')}
    return fields, audit
