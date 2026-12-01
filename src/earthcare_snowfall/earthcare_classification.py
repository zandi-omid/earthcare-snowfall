"""Analysis-only synergetic classes; never apply these codes to CPR or ATLID."""

import json
import re

import numpy as np

from earthcare_snowfall.inspect_ac_tc import parse_definition


REFERENCE = "AC-TC_PDD_v11.6.pdf, Sections 6.2.2.4-6.2.2.7, pages 12-15"
NATIVE = {
    -1: "unknown", 0: "ground", 1: "clear", 2: "possible rain (clutter)",
    3: "possible snow (clutter)", 4: "possible cloud (clutter)", 5: "heavy rain",
    6: "heavy mixed-phase precipitation", 7: "no rain or ice (possible liquid)",
    8: "liquid cloud", 9: "drizzling liquid cloud", 10: "warm rain", 11: "cold rain",
    12: "melting snow", 13: "snow (possible liquid)", 14: "snow (no liquid)",
    15: "rimed snow (possible liquid)", 16: "rimed snow and supercooled liquid",
    17: "snow and supercooled liquid", 18: "supercooled liquid",
    19: "ice cloud (possible liquid)", 20: "ice and supercooled liquid",
    21: "ice cloud (no liquid)", 22: "stratospheric ice", 23: "STS (PSC Type I)",
    24: "NAT (PSC Type II)", 25: "insects", 26: "dust", 27: "sea salt",
    28: "continental pollution", 29: "smoke", 30: "dusty smoke", 31: "dusty mix",
    32: "stratospheric ash", 33: "stratospheric sulfate", 34: "stratospheric smoke",
}
# ID, label, native codes, overview ID, stable color.
DETAIL = [
    (1, "Snow, no liquid", [14], 1, "#1678d4"),
    (2, "Snow, possible liquid", [13], 1, "#53b5f0"),
    (3, "Snow and supercooled liquid", [17], 1, "#00a8b5"),
    (4, "Rimed snow, possible liquid", [15], 2, "#863caf"),
    (5, "Rimed snow and supercooled liquid", [16], 2, "#c16ad1"),
    (6, "Melting snow", [12], 3, "#ed7662"),
    (7, "Rain / heavy mixed-phase precipitation", [5,6,10,11], 4, "#cb1d32"),
    (8, "Liquid cloud / drizzle / possible liquid", [7,8,9,18], 5, "#f5cd45"),
    (9, "Ice cloud / stratospheric cloud", list(range(19,25)), 5, "#a5dbea"),
    (10, "Clear", [1], 6, "#ffffff"),
    (11, "Possible rain in clutter", [2], 7, "#d39859"),
    (12, "Possible snow in clutter", [3], 7, "#d8a8bb"),
    (13, "Possible cloud in clutter", [4], 7, "#aaa76b"),
    (14, "Unknown", [-1], 8, "#8b8b8b"),
    (15, "Ground", [0], 9, "#79573e"),
    (16, "Insects", [25], 10, "#779835"),
    (17, "Aerosols", list(range(26,35)), 10, "#557b63"),
]
OVERVIEW = {
    1: ("Snow", "#1678d4"), 2: ("Rimed snow", "#a64fc0"),
    3: ("Melting snow", "#ed7662"), 4: ("Other precipitation", "#cb1d32"),
    5: ("Other cloud", "#a5dbea"), 6: ("Clear", "#ffffff"),
    7: ("Clutter/uncertain", "#d39859"), 8: ("Unknown", "#8b8b8b"),
    9: ("Ground", "#79573e"), 10: ("Other targets", "#557b63"),
}
SPECIAL = {100: ("Missing input", "#eadcf2"),
           101: ("Failed alignment", "#ff00be"),
           102: ("Unexpected or unverified code", "#191919")}
CONFIDENCE = {0: ("High", "#288953"), 1: ("Moderate", "#eccb45"),
              2: ("Low", "#df714b"), 3: ("No data (native code 16)", "#777777"), **SPECIAL}
MASKS = {"snow_mask": [13,14,15,16,17], "melting_snow_mask": [12],
         "snow_including_melting_mask": [12,13,14,15,16,17], "possible_snow_clutter_mask": [3]}


def normalized(text):
    return re.sub(r"[^a-z0-9]", "", text.lower())


def default_mapping():
    return {"groups": [dict(id=i, label=label, codes=codes, overview=overview, color=color)
                       for i,label,codes,overview,color in DETAIL]}


def validate_mapping(mapping):
    groups = mapping["groups"]
    codes = [c for g in groups for c in g["codes"]]
    ids = [g["id"] for g in groups]
    if len(codes) != len(set(codes)) or set(codes) != set(NATIVE):
        raise ValueError("mapping must assign every documented synergetic code exactly once")
    if len(ids) != len(set(ids)) or any(not isinstance(i,int) or not 1 <= i < 100 for i in ids):
        raise ValueError("detailed IDs must be unique integers 1-99; 100-102 are reserved")
    if any(g["overview"] not in OVERVIEW for g in groups):
        raise ValueError("unsupported overview group")
    from matplotlib.colors import is_color_like
    if any(not is_color_like(g["color"]) for g in groups):
        raise ValueError("invalid category color")
    return mapping


def classification_groups(values, definitions, mapping=None, alignment=None):
    """Unknown is a real class; missing/failed/unverified remain separate IDs."""
    mapping = validate_mapping(mapping or default_mapping())
    values = np.ma.asarray(values, dtype=float).filled(np.nan)
    detail = np.full(values.shape, 102, dtype=np.int16)
    overview = detail.copy()
    missing = ~np.isfinite(values)
    detail[missing] = overview[missing] = 100
    verified = {code for code,meaning in NATIVE.items()
                if normalized(definitions.get(code, "")) == normalized(meaning)}
    for group in mapping["groups"]:
        selected = np.isin(values, [c for c in group["codes"] if c in verified])
        detail[selected], overview[selected] = group["id"], group["overview"]
    if alignment is not None:
        failed = np.broadcast_to(np.asarray(alignment)[:,None] == 1, values.shape)
        detail[failed] = overview[failed] = 101
        unavailable = np.broadcast_to(np.asarray(alignment)[:,None] == 2, values.shape)
        detail[unavailable] = overview[unavailable] = 100
    valid = np.isin(values, sorted(verified - {-1})) & (detail < 100)
    masks = {}
    for name,codes in MASKS.items():
        mask = np.full(values.shape, -1, dtype=np.int8)
        mask[valid] = np.isin(values[valid], codes).astype(np.int8)
        masks[name] = mask
    return detail, overview, masks


def confidence_categories(values, definitions, alignment=None):
    values = np.ma.asarray(values,dtype=float).filled(np.nan)
    out = np.full(values.shape, 102, dtype=np.int16)
    out[~np.isfinite(values)] = 100
    for code in range(17):
        word = "high confidence" if code<4 else "moderate confidence" if code<10 else "low confidence" if code<16 else "no data"
        if word in definitions.get(code, "").lower():
            out[values==code] = 0 if code<4 else 1 if code<10 else 2 if code<16 else 3
    if alignment is not None:
        out[np.broadcast_to(np.asarray(alignment)[:,None]==1,values.shape)] = 101
        out[np.broadcast_to(np.asarray(alignment)[:,None]==2,values.shape)] = 100
    return out


def evaluation_mask(quality, valid_values, subset="strict", definitions=None):
    """Optional bin-level selection, never applied during dataset construction."""
    codes = {"strict": [0], "expanded": list(range(8)), "failed": [8,9]}
    if subset not in codes:
        raise ValueError("subset must be strict, expanded or failed")
    q = np.ma.asarray(quality,dtype=float).filled(np.nan)
    values = np.ma.asarray(valid_values,dtype=float).filled(np.nan)
    if definitions is not None:
        expected = {0:"good",1:"unconverged",2:"optional radar",3:"optional radar",
                    4:"optional passive",5:"optional passive",6:"optional observations",
                    7:"optional observations",8:"mandatory observation",9:"convergence failed"}
        if any(expected[c] not in definitions.get(c, "").lower() for c in codes[subset]):
            raise ValueError("ACM-CAP quality definitions do not verify this selection")
    selected = np.isin(q,codes[subset])
    if values.ndim>1:
        selected = selected[:,None]
    return selected & np.isfinite(values)


def flag_attrs(table):
    keys = sorted(table)
    return dict(flag_values=np.array(keys,dtype="i2"),
                flag_meanings=" ".join(re.sub(r"[^a-z0-9]+","_",table[k][0].lower()).strip("_") for k in keys),
                category_labels=json.dumps({str(k):table[k][0] for k in keys}),
                category_colors=json.dumps({str(k):table[k][1] for k in keys}))


def audit_variable(variable, read):
    definitions = parse_definition(getattr(variable,"definition",None))
    values = read(variable)
    codes,counts = np.unique(values[np.isfinite(values)],return_counts=True)
    return dict(dimensions=list(variable.dimensions),dtype=str(variable.dtype),
                attributes={key:str(variable.getncattr(key)) for key in variable.ncattrs()},
                counts={str(c):int(n) for c,n in zip(codes,counts)},
                missing_count=int((~np.isfinite(values)).sum()),
                unresolved_codes=[float(c) for c in codes if c not in definitions],
                definitions=definitions)


def write_field(group, name, values, dims, attrs):
    variable=group.createVariable(name,values.dtype,dims,zlib=True,complevel=2)
    variable.setncatts(attrs)
    variable[:]=values
    np.testing.assert_array_equal(variable[:],values)


def add_analysis_group(dataset, mapping, alignment_audit):
    """Write analysis fields into the same atomic product as native collocation."""
    from earthcare_snowfall.earthcare_atms_pipeline import decoded
    mapping=validate_mapping(mapping)
    tc,acm=dataset.groups['AC__TC__2B'],dataset.groups['ACM_CAP_2B']
    group=dataset.createGroup('ANALYSIS_CLASSIFICATION')
    group.createDimension('profile',len(tc.dimensions['profile']))
    group.createDimension('bin',len(tc.dimensions['bin']))
    group.reference=REFERENCE
    group.mapping_json=json.dumps(mapping,sort_keys=True)
    group.description='Analysis groupings from synergetic classification only; not surface snowfall'
    alignment=np.zeros(dataset.total_profiles,dtype='i1')
    write_field(group,'alignment_status',alignment,('profile',),dict(
        flag_values=np.array([0,1,2],dtype='i1'),flag_meanings='verified failed unavailable'))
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
        values=decoded(v) if v is not None else np.full((dataset.total_profiles,len(group.dimensions['bin'])),np.nan)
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
                interpretation='Categorical confidence; no screening applied'))
    group.alignment_audit_json=json.dumps(alignment_audit)
    group.source_field_audit_json=json.dumps(audit)
    group.unavailable_fields_json=json.dumps([name for name in (
        'synergetic_target_classification','synergetic_target_classification_medium_resolution',
        'synergetic_target_classification_low_resolution','CPR_target_classification',
        'ATLID_target_classification','quality_status','quality_medium_resolution_status',
        'quality_low_resolution_status','CPR_ATLID_status','CPR_detection_status','ATLID_detection_status') if name not in tc.variables])
