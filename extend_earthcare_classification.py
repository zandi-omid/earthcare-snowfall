#!/usr/bin/env python3
"""Extend completed coincidence products without rerunning or altering matching."""

import argparse
from contextlib import nullcontext
import hashlib
import json
from pathlib import Path
import shutil
from datetime import datetime, timezone

import netCDF4
import numpy as np

from earthcare_atms_pipeline import align_ac_tc, decoded, digest, verify_output, write_manifest
from earthcare_classification import (NATIVE, OVERVIEW, SPECIAL, CONFIDENCE, REFERENCE,
    classification_groups, confidence_categories, default_mapping, validate_mapping,
    flag_attrs, audit_variable)
from inspect_ac_tc import parse_definition


def write_field(group, name, values, dims, attrs):
    v=group.createVariable(name,values.dtype,dims,zlib=True,complevel=2)
    v.setncatts(attrs)
    v[:]=values
    np.testing.assert_array_equal(v[:],values)


def verify_extension(path, extension_digest, dataset=None):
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


def extend(path, output, source_root, mapping):
    with netCDF4.Dataset(path) as ds:
        record=verify_output(path,ds.processing_digest,dataset=ds)
        source_acm=list(source_root.rglob(record['source_acm']))
        source_tc=list(source_root.rglob(record['source_ac_tc']))
        if len(source_acm)!=1 or len(source_tc)!=1:
            raise ValueError("need one authoritative native ACM-CAP and AC-TC file to reverify alignment")
        ci,alignment_audit=align_ac_tc(source_acm[0],source_tc[0])
        tc=ds.groups['AC__TC__2B']
        # Check that the actual native classification still agrees with the stored product.
        with netCDF4.Dataset(source_tc[0]) as original:
            original.set_auto_maskandscale(False)
            tc.set_auto_maskandscale(False)
            for name in tc.variables:
                if name not in original.groups['ScienceData'].variables:
                    continue
                v=original.groups['ScienceData'][name]
                if 'along_track' in v.dimensions:
                    if v.dimensions[0]!='along_track':
                        raise ValueError("unsupported native AC-TC profile axis")
                    for start in range(0,len(ci),256):
                        np.testing.assert_array_equal(tc[name][start:start+256],v[ci[start:start+256]])
        software=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name('earthcare_classification.py').read_bytes()).hexdigest()
        extension_digest=digest(dict(parent=ds.processing_digest,software=software,mapping=mapping))
        parent_summary=dict(total=int(ds.total_profiles),matched=int(ds.matched_profiles))
        if 'ANALYSIS_CLASSIFICATION' in ds.groups:
            if json.loads(ds.groups['ANALYSIS_CLASSIFICATION'].mapping_json)!=mapping:
                raise ValueError('integrated product already has a different mapping; rerun construction with the intended mapping')
            verify_extension(path,ds.classification_extension_digest,dataset=ds)
            return dict(scene_input=str(path),source=str(path),output_filename=str(path),
                        processing_status='skipped_verified',**parent_summary)
    output.mkdir(parents=True,exist_ok=True)
    target=output/(path.stem+f'_classes_{extension_digest[:12]}.nc')
    if target.exists():
        verify_extension(target,extension_digest)
        return dict(scene_input=str(path),source=str(path),output_filename=str(target),processing_status='skipped_verified',**parent_summary)
    partial=target.with_suffix('.nc.part')
    shutil.copyfile(path,partial)
    with netCDF4.Dataset(partial,'a') as ds:
        tc,acm=ds.groups['AC__TC__2B'],ds.groups['ACM_CAP_2B']
        group=ds.createGroup('ANALYSIS_CLASSIFICATION')
        group.createDimension('profile',len(tc.dimensions['profile']))
        group.createDimension('bin',len(tc.dimensions['bin']))
        group.reference=REFERENCE
        group.mapping_json=json.dumps(mapping,sort_keys=True)
        group.description='Analysis groupings from synergetic classification only; not surface snowfall'
        alignment=np.zeros(ds.total_profiles,dtype='i1')
        write_field(group,'alignment_status',alignment,('profile',),
                    dict(flag_values=np.array([0,1,2],dtype='i1'),flag_meanings='verified failed unavailable'))
        detailed={g['id']:(g['label'],g['color']) for g in mapping['groups']}
        audit={}
        for name,v in tc.variables.items():
            if any(word in name for word in ('classification','status')):
                audit['AC__TC__2B/'+name]=audit_variable(v,decoded)
        for name in ('quality_status','convergence_status','synergy_status'):
            if name in acm.variables:
                audit['ACM_CAP_2B/'+name]=audit_variable(acm[name],decoded)
        for suffix in ('','_medium_resolution','_low_resolution'):
            source='synergetic_target_classification'+suffix
            v=tc.variables.get(source)
            values=decoded(v) if v is not None else np.full((ds.total_profiles,len(group.dimensions['bin'])),np.nan)
            definitions=parse_definition(getattr(v,'definition',None)) if v is not None else {}
            detail,overview,masks=classification_groups(values,definitions,mapping,alignment)
            attrs=dict(source_variable='AC__TC__2B/'+source,grouping_type='user analysis choice, not product-prescribed')
            write_field(group,'detailed_group'+suffix,detail,('profile','bin'),dict(**flag_attrs({**detailed,**SPECIAL}),**attrs))
            write_field(group,'overview_group'+suffix,overview,('profile','bin'),dict(**flag_attrs({**OVERVIEW,**SPECIAL}),**attrs))
            for name,mask in masks.items():
                write_field(group,name+suffix,mask,('profile','bin'),dict(
                    flag_values=np.array([-1,0,1],dtype='i1'),flag_meanings='unavailable_or_unknown false true',
                    interpretation='Classification only, not confirmed snowfall at ground',**attrs))
        for name in ('quality_status','quality_medium_resolution_status','quality_low_resolution_status'):
            if name in tc.variables:
                v=tc[name]
                categories=confidence_categories(decoded(v),parse_definition(getattr(v,'definition',None)),alignment)
                write_field(group,'confidence_'+name,categories,('profile','bin'),dict(
                    **flag_attrs(CONFIDENCE),source_variable='AC__TC__2B/'+name,
                    interpretation='Categorical confidence, not a continuous quality score; no screening applied'))
        group.alignment_audit_json=json.dumps(alignment_audit)
        group.source_field_audit_json=json.dumps(audit)
        group.unavailable_fields_json=json.dumps([name for name in (
            'synergetic_target_classification','synergetic_target_classification_medium_resolution',
            'synergetic_target_classification_low_resolution','CPR_target_classification',
            'ATLID_target_classification','quality_status','quality_medium_resolution_status',
            'quality_low_resolution_status','CPR_ATLID_status','CPR_detection_status','ATLID_detection_status') if name not in tc.variables])
        ds.classification_extension_version='001'
        ds.classification_extension_digest=extension_digest
        ds.classification_extension_software_sha256=software
        ds.classification_extension_parent=str(path)
        ds.classification_extension_created_utc=datetime.now(timezone.utc).isoformat()
        ds.classification_extension_complete=1
    verify_extension(partial,extension_digest)
    partial.replace(target)
    return dict(scene_input=str(path),source=str(path),output_filename=str(target),processing_status='completed',**parent_summary)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('files',type=Path,nargs='*')
    parser.add_argument('--input-dir',type=Path)
    parser.add_argument('--output-dir',type=Path,default=Path('collocation_datasets/classified'))
    parser.add_argument('--source-root',type=Path,default=Path('earthcare_data'))
    parser.add_argument('--mapping',type=Path)
    parser.add_argument('--plot',choices=['detailed','overview','snow-focused'])
    args=parser.parse_args()
    mapping=validate_mapping(json.loads(args.mapping.read_text()) if args.mapping else default_mapping())
    files=sorted(set(args.files+(list(args.input_dir.glob('*.nc')) if args.input_dir else [])))
    if not files:
        parser.error('supply completed coincidence .nc files or --input-dir')
    records=[]
    args.output_dir.mkdir(parents=True,exist_ok=True)
    import fcntl
    with (args.output_dir/'.classification.lock').open('a') as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error('another extension job is using this output directory')
        for path in files:
            try:
                if not path.is_file() or path.suffix!='.nc':
                    raise ValueError('only completed .nc files are accepted')
                result=extend(path,args.output_dir,args.source_root,mapping)
                if args.plot:
                    from plot_earthcare_classification import plot
                    plot(Path(result['output_filename']),args.plot)
            except Exception as exc:
                result=dict(scene_input=str(path),source=str(path),output_filename=str(path),processing_status='failed',error=f'{type(exc).__name__}: {exc}')
            records.append(result)
            write_manifest(args.output_dir/'classification_manifest.json',records)
            print(f'[{len(records)}/{len(files)}] {path.name}: {result["processing_status"]}'+(' '+result['error'] if 'error' in result else ''),flush=True)
    return int(any(r['processing_status']=='failed' for r in records))


if __name__=='__main__':
    raise SystemExit(main())
