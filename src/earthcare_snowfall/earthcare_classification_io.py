"""Validate integrated AC-TC analysis fields against preserved native codes."""

from contextlib import nullcontext
import json

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_classification import classification_groups, confidence_categories
from earthcare_snowfall.inspect_ac_tc import parse_definition


def verify_extension(path, extension_digest, dataset=None):
    from earthcare_snowfall.earthcare_atms_pipeline import decoded, verify_output
    with (nullcontext(dataset) if dataset is not None else netCDF4.Dataset(path)) as ds:
        verify_output(path,ds.processing_digest,dataset=ds)
        if ds.classification_extension_digest!=extension_digest or ds.classification_extension_complete!=1:
            raise ValueError("classification extension not complete or incompatible")
        group=ds.groups['ANALYSIS_CLASSIFICATION']
        for name in ('detailed_group','overview_group','snow_mask','melting_snow_mask',
                     'snow_including_melting_mask','possible_snow_clutter_mask','alignment_status'):
            if name not in group.variables:
                raise ValueError(f"missing derived field {name}")
        if len(group.dimensions['profile'])!=ds.total_profiles:
            raise ValueError("classification profile count changed")
        mapping=json.loads(group.mapping_json)
        tc=ds.groups['AC__TC__2B']
        for suffix in ('','_medium_resolution','_low_resolution'):
            v=tc.variables.get('synergetic_target_classification'+suffix)
            values=decoded(v) if v is not None else np.full(group['detailed_group'+suffix].shape,np.nan)
            definitions=parse_definition(getattr(v,'definition',None)) if v is not None else {}
            detail,overview,masks=classification_groups(values,definitions,mapping,group['alignment_status'][:])
            np.testing.assert_array_equal(group['detailed_group'+suffix][:],detail)
            np.testing.assert_array_equal(group['overview_group'+suffix][:],overview)
            for name,values in masks.items():
                np.testing.assert_array_equal(group[name+suffix][:],values)
        for name in ('quality_status','quality_medium_resolution_status','quality_low_resolution_status'):
            if name in tc.variables:
                v=tc[name]
                expected=confidence_categories(decoded(v),parse_definition(getattr(v,'definition',None)),group['alignment_status'][:])
                np.testing.assert_array_equal(group['confidence_'+name][:],expected)
