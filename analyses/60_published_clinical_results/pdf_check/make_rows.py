"""Build rows_from_pdfs.json and audit_rows_added.csv from the PDFs read in pdfcheck (values typed from the PDF text).
Run: PYTHONDONTWRITEBYTECODE=1 python3 -B make_rows.py   (imports ../audit/relax.py read-only)"""
import sys, json, csv, math
sys.dont_write_bytecode = True
sys.path.insert(0, '../audit')
import relax

COMMON_C = dict(
    cohort_id='UCL_Toosy_RRMS_2020', disease='MS (RRMS)', pmid='31682198', doi='10.1177/1352458519885107',
    title='Reduced neurite density in the brain and cervical spinal cord in relapsing-remitting multiple sclerosis: A NODDI study.',
    authors='Collorone S, Cawley N, Grussu F, Prados F, Tona F, Calvi A, Kanber B, Schneider T, Kipp L, Zhang H, Alexander DC, Thompson AJ, Toosy A, Wheeler-Kingshott CAG, Ciccarelli O',
    journal='Multiple sclerosis (Houndmills, Basingstoke, England)', year=2020,
    age_pat='39.4 +/- 6.6 y (all 28 recruited; Table 2)', age_ctrl='36.6 +/- 12.5 y (all 20 recruited; Table 2)',
    vendor_model='Philips Achieva 3T, multi-transmit, Quasar Dual gradient 40/80 mT/m, 32-channel head coil (brain)',
    field_T=3.0, TE_source='paper methods (Table 1)', fitter='NODDI MATLAB toolbox, default settings',
    index_name='NDI (neurite density index)', access='full text',
    shares_controls_with='', status='included')

brain = dict(COMMON_C, study_id='Collorone2020a', tissue_class='NAWM', n_pat=24, n_ctrl=16, TE_ms=91, TR_ms='12000 (approximate, cardiac gated, 12 heartbeats)',
    bvalues='300 (8 directions in text; 6 in Table 1 footnote), 1000 (30), 2855 (60); 8 b=0 images (text)',
    region='brain normal-appearing white matter (lesion masks registered to NODDI maps; tissue-specific values; T1 lesion-filled before segmentation)',
    region_rule='whole brain NAWM; the only brain WM row printed',
    ndi_ctrl=0.60, ndi_ctrl_sd=0.03, ndi_pat=0.57, ndi_pat_sd=0.03, sd_type='SD (Table 4 note: mean +/- standard deviation)',
    location='Table 4 (p. 1653), row "NDI WM": RRMS 0.57 +/- 0.03, HCs 0.60 +/- 0.03, standardized B -0.35, p 0.032. Text p. 1650: B = -0.021, 95% CI -0.041 to -0.002, p = 0.032. n analysed: Results p. 1650.',
    raw_or_adjusted='means in Table 4 are not stated to be adjusted (presented as mean +/- SD; the Table 4 footnote says the p-value comes from a linear model adjusted for age, sex and tissue volume); the 0.021 in the text is the regression coefficient adjusted for age and sex',
    notes='28 RRMS and 20 HC recruited; 24 vs 16 analysed in brain after quality checks. Raw printed difference 0.03 (two decimals), adjusted B -0.021. Table 4 header says "neurite dispersion index" in the footnote, a typo for density. Manuscript supplement cites this table as Table 2; in the PDF it is Table 4. Means are given to two decimals only, so d has rounding uncertainty (see make_rows output).')

spine = dict(COMMON_C, study_id='Collorone2020a', tissue_class='WM-other', n_pat=27, n_ctrl=18, TE_ms=65.5, TR_ms='12000 (approximate, cardiac gated)',
    bvalues='1000 (30 directions), 2855 (60 directions), 3 b=0 (text); Table 1 footnote c: b = 1000/2855',
    status='extra, not brain WM: spinal cord (author decides; not in the main set)',
    vendor_model='Philips Achieva 3T, 16-channel neurovascular coil (spinal cord)',
    region='cervical spinal cord, whole WM (C2/3, six central slices; lesions NOT excluded)',
    region_rule='spinal cord; outside the brain-WM scope of the audit',
    ndi_ctrl=0.58, ndi_ctrl_sd=0.06, ndi_pat=0.52, ndi_pat_sd=0.07, sd_type='SD (Table 4 note)',
    location='Table 4 (p. 1653), row "NDI whole WM" (spinal cord): RRMS 0.52 +/- 0.07, HCs 0.58 +/- 0.06, standardized B -0.45, p 0.015. Text p. 1651: B = -0.07, 95% CI -0.11 to -0.03, p = 0.001.',
    raw_or_adjusted='as for the brain row',
    notes='Spinal-cord WM, TE 65.50 ms (Table 1, Spine DWI). Spinal cord lesions not excluded (Limitations, p. 1652). Not brain white matter, so kept out of the main set.')

bussy = dict(study_id='Bussy2026a', cohort_id='BrainLaus_Lausanne', disease='SVD (community, ageing WMH)', tissue_class='WMH', pmid='42249443', doi='10.1093/brain/awag200',
    title='White matter microstructure fingerprint of cerebral small vessel disease', authors='Bussy A, Cathala C, Carneiro F, Kherif F, Lutti A, Draganski B',
    journal='Brain', year=2026, n_pat=363, n_ctrl=363, age_pat='55.5 +/- 22.3 y (range 19.8-89.4 in abstract; 48.8% male)', age_ctrl='same persons (within-person WMH vs NAWM)',
    vendor_model='Siemens Magnetom Prisma 3T, 64-channel head coil', field_T=3.0, TE_ms=69, TE_source='paper methods (Diffusion-weighted protocol, p. 6)', TR_ms=7400,
    bvalues='650 (15 directions), 1000 (30), 2000 (60), b=0 (13)', fitter='AMICO (NODDI), after MRtrix3 denoising and Gibbs removal; EDDY (FSL 5.0)',
    region='WMH vs NAWM, whole brain and by lobe / PVWM / DWM / SWM / geodesic layers', region_rule='within-person WMH vs NAWM',
    ndi_ctrl=None, ndi_ctrl_sd=None, ndi_pat=None, ndi_pat_sd=None, sd_type='not printed',
    location='Only standardized paired effects printed: Cohen dz (WMH vs NAWM) for ICVF -3.14, ISOVF 1.63, OD -1.10, MTsat -3.28, R1 -3.64, R2* -3.28, FA -1.47, MD 3.16, g-ratio -0.43 (Results p. 11-12). Group means appear in Figure 2A as z-scores only; raw means may be in Supplementary Table 4 (not in the PDF).',
    raw_or_adjusted='not applicable (no means printed)', index_name='ICVF (AMICO NODDI), ISOVF, OD', access='full text (accepted manuscript)', status='excluded: no printed means',
    shares_controls_with='', notes='Accepted-manuscript PDF; supplementary material not supplied. Protocol cited as ref. 34 (Slater et al., Hum Brain Mapp 2019;40:2252-2268). d, d/TE and sensitivity values not computable: no raw means. Within-person design.')

rows = [brain, spine, bussy]
for r in rows:
    c, p, te = r['ndi_ctrl'], r['ndi_pat'], r['TE_ms']
    if c and p and te:
        r.update(relax.row(c, p, te))
        r['var_d'] = (r['ndi_ctrl_sd'] / (c * (1 - c))) ** 2 / r['n_ctrl'] + (r['ndi_pat_sd'] / (p * (1 - p))) ** 2 / r['n_pat']
json.dump(rows, open('rows_from_pdfs.json', 'w'), indent=1, ensure_ascii=False)

keys = ['study_id','disease','tissue_class','status','access','flag','region','field_T','TE_ms','ndi_ctrl','ndi_pat','d','d_per_TE','ext_pct','both_pct','var_d','journal','sd_type']
with open('audit_rows_added.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(keys)
    for r in rows:
        w.writerow([str(r.get(k, ''))[:60] if k == 'region' else ('' if r.get(k) is None else r.get(k, '')) for k in keys])

# self-check against the manuscript row, and rounding envelope
b = relax.row(0.60, 0.57, 91)
print('brain row', {k: round(v, 3) for k, v in b.items()})
assert round(b['d_per_TE'], 2) == -1.36 and round(b['ext_pct'], 1) == 7.6 and round(b['both_pct'], 1) == 23.6
lo = relax.row(0.595, 0.575, 91); hi = relax.row(0.605, 0.565, 91)
print('rounding envelope d/TE', round(lo['d_per_TE'], 2), 'to', round(hi['d_per_TE'], 2), '; ext', round(lo['ext_pct'], 1), round(hi['ext_pct'], 1), '; both', round(lo['both_pct'], 1), round(hi['both_pct'], 1))
adj = relax.row(0.60, 0.60 - 0.021, 91); print('adjusted B -0.021 as raw difference: d/TE', round(adj['d_per_TE'], 2), 'ext', round(adj['ext_pct'], 1), 'both', round(adj['both_pct'], 1))
print('spine', {k: round(v, 3) for k, v in relax.row(0.58, 0.52, 65.5).items()})
print('Brandhofe pct', (113.03 - 102.9) / 102.9 * 100)
print('Gong means', (82+83)/2, (51+53)/2, 82/51, 83/53, 82.5/52)
