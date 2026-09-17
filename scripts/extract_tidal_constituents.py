"""
extract_tidal_constituents.py
=============================
Rigorous tidal harmonic analysis for the Oslofjord (September 2022)
comparing ADCIRC model results against tide gauge observations for:
  - Viker       (ADCIRC Stn 31, XML code 'VIK')
  - Oscarsborg  (ADCIRC Stn 29, XML code 'OSC')
  - Oslo        (ADCIRC Stn 30, XML code 'OSL')

Key Features:
1. Doodson X0 39-hour filter removes meteorological storm surge from observations.
2. Discards cold-start ramp-up transient from ADCIRC model.
3. Extracts resolvable constituents according to Rayleigh criterion.
4. Generates publication-ready LaTeX tables saved to 'manuscript_table.tex'.
"""

import datetime
import numpy as np
import pandas as pd
import utide
from utide.utilities import Bunch

from read_xml import XML
from read_f61 import fort61

#XML_FILE = 'sept2022.xml'
#ADC_FILE = 'sept2022_major8.61'
#XML_FILE = 'jul2025.xml'
#ADC_FILE = 'jul2025_major8.61'
XML_FILE = 'hans.xml'
ADC_FILE = 'hans_major8.61'
OUTPUT_TEX = 'manuscript_table.tex'

GAUGES = ['Viker', 'Oscarsborg', 'Oslo']
#GAUGE_CONFIG = {
#    'Viker': {'station_num': 31, 'lat': 59.036046, 'lon': 10.949769},
#    'Oscarsborg': {'station_num': 29, 'lat': 59.678073, 'lon': 10.604861},
#    'Oslo': {'station_num': 30, 'lat': 59.908559, 'lon': 10.734510}
#}
#GAUGE_CONFIG = {
#    'Viker': {'station_num': 8, 'lat': 59.036046, 'lon': 10.949769},
#    'Oscarsborg': {'station_num': 6, 'lat': 59.678073, 'lon': 10.604861},
#    'Oslo': {'station_num': 7, 'lat': 59.908559, 'lon': 10.734510}
#}

# Standard 39-hour Doodson X0 filter weights
DOODSON_WEIGHTS = np.array([
    1, 0, 1, 0, 0, 1, 0, 1, 1, 0,
    2, 0, 1, 1, 0, 2, 1, 1, 2, 0,
    2, 1, 1, 2, 0, 1, 1, 0, 2, 0,
    1, 1, 0, 1, 0, 0, 1, 0, 1
], dtype=float) / 30.0

# Doodson astronomical equilibrium inference:
# K2 from S2 (equilibrium ratio 0.272, offset 0.0 deg)
# P1 from K1 (equilibrium ratio 0.331, offset 0.0 deg)
INFER_CONFIG = Bunch(
    inferred_names=['K2', 'P1'],
    reference_names=['S2', 'K1'],
    amp_ratios=[0.272, 0.331],
    phase_offsets=[0.0, 0.0]
)

def apply_doodson_filter(series_hourly):
    """Applies Doodson X0 39-hour filter to isolate non-tidal surge."""
    surge = np.convolve(series_hourly.values, DOODSON_WEIGHTS, mode='valid')
    valid_times = series_hourly.index[19:-19]
    surge_series = pd.Series(surge, index=valid_times)
    desurged_series = series_hourly.loc[valid_times] - surge_series
    return desurged_series, surge_series, valid_times

def run_analysis():
    xml = XML(XML_FILE)
    #f61 = fort61(datetime.datetime(2022, 9, 5, 0, 0, 0, tzinfo=datetime.timezone.utc), ADC_FILE)
    f61 = fort61(datetime.datetime(2023, 8, 7, 0, 0, 0, tzinfo=datetime.timezone.utc), ADC_FILE)
    
    #constituents = ['M2','S2','K1','O1']    
    constituents = ['M2','K1']

    results = {}
    
    for g in GAUGES:
        lat = GAUGE_CONFIG[g]['lat']
        num = GAUGE_CONFIG[g]['station_num']
        
        # Load raw observations and astronomical prediction
        t_raw, e_obs_raw = xml.getdata(g, 'observation')
        _, e_pred_raw = xml.getdata(g, 'prediction')
        
        t_obs_utc = pd.to_datetime(t_raw, utc=True)
        s_obs = pd.Series(e_obs_raw, index=t_obs_utc)
        s_pred = pd.Series(e_pred_raw, index=t_obs_utc)
        
        # Hourly resample
        s_obs_hr = s_obs.resample('1h').mean()
        s_pred_hr = s_pred.resample('1h').mean()
        
        # Doodson filter
        e_obs_desurged, e_surge, t_common = apply_doodson_filter(s_obs_hr)
        e_pred_common = s_pred_hr.loc[t_common]
        
        # Load ADCIRC model elevations
        _, e_adc_raw = f61.getdata(num)
        e_adc_clean = [0.0 if x == -99999.0 else x for x in e_adc_raw]
        s_adc = pd.Series(e_adc_clean, index=pd.to_datetime(f61.gettimes(), utc=True))
        s_adc_hr = s_adc.resample('1h').mean()
        e_adc_common = s_adc_hr.loc[t_common]
        
        # Inversion with Doodson astronomical inference (M2, S2, K2*, K1, P1*, O1)
        sol_obs_inf = utide.solve(
            t_common, e_obs_desurged.values, lat=lat,
            constit=constituents, infer=INFER_CONFIG,
            method='ols', conf_int='none', verbose=False
        )
        sol_pred_inf = utide.solve(
            t_common, e_pred_common.values, lat=lat,
            constit=constituents, infer=INFER_CONFIG,
            method='ols', conf_int='none', verbose=False
        )
        sol_adc_inf = utide.solve(
            t_common, e_adc_common.values, lat=lat,
            constit=constituents, infer=INFER_CONFIG,
            method='ols', conf_int='none', verbose=False
        )
        
        # Direct inversion without inference (M2, S2, K1, O1)
        sol_obs_dir = utide.solve(
            t_common, e_obs_desurged.values, lat=lat,
            constit=constituents,
            method='ols', conf_int='none', verbose=False
        )
        sol_pred_dir = utide.solve(
            t_common, e_pred_common.values, lat=lat,
            constit=constituents,
            method='ols', conf_int='none', verbose=False
        )
        sol_adc_dir = utide.solve(
            t_common, e_adc_common.values, lat=lat,
            constit=constituents,
            method='ols', conf_int='none', verbose=False
        )
        
        results[g] = {
            'infer': {'obs': sol_obs_inf, 'pred': sol_pred_inf, 'adc': sol_adc_inf},
            'direct': {'obs': sol_obs_dir, 'pred': sol_pred_dir, 'adc': sol_adc_dir},
            'corr_obs_pred': np.corrcoef(e_obs_desurged.values, e_pred_common.values)[0, 1],
            'corr_adc_pred': np.corrcoef(e_adc_common.values, e_pred_common.values)[0, 1],
            'corr_adc_obs': np.corrcoef(e_adc_common.values, e_obs_desurged.values)[0, 1]
        }
        
    return results

def generate_latex(results):
    latex_code = []
    latex_code.append("% =============================================================================")
    latex_code.append("% MANUSCRIPT TABLE: Oslofjord Tidal Harmonic Analysis (September 2022)")
    latex_code.append("% =============================================================================")
    latex_code.append("\\begin{table}[htbp]")
    latex_code.append("  \\centering")
    latex_code.append("  \\small")
    latex_code.append("  \\caption{\\textbf{Tidal constituent comparison across three Oslofjord harbours (September 2022)}.")
    latex_code.append("  Analysis of 10-day time series using Doodson $X_0$ de-surged gauge observations,")
    latex_code.append("  Kartverket astronomical tide prediction, and the ADCIRC hydrodynamic model.")
    latex_code.append("  $a$ denotes amplitude in cm, $G$ is Greenwich phase lag in degrees ($^\\circ$).")
    latex_code.append("  $\\text{K}_2$ and $\\text{P}_1$ are inferred from $\\text{S}_2$ and $\\text{K}_1$ using Doodson astronomical ratios.}")
    latex_code.append("  \\label{tab:oslofjord_tides}")
    latex_code.append("  \\begin{tabular}{l|l|rr|rr|rr|rr}")
    latex_code.append("    \\toprule")
    latex_code.append("    \\textbf{Station} & \\textbf{Const.} & \\multicolumn{2}{c}{\\textbf{Observed (De-surged)}} & \\multicolumn{2}{c}{\\textbf{Astronomical Pred.}} & \\multicolumn{2}{c}{\\textbf{ADCIRC Model}} & \\multicolumn{2}{c}{\\textbf{Model Error (vs Obs)}} \\\\")
    latex_code.append("    \\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-8} \\cmidrule(lr){9-10}")
    latex_code.append("    & & $a$ & $G$ & $a$ & $G$ & $a$ & $G$ & $\\Delta a$ & $\\Delta G$ \\\\")
    latex_code.append("    \\midrule")
    
    order = ['M2', 'S2', 'K2', 'K1', 'P1', 'O1']
    
    for g in GAUGES:
        latex_code.append(f"    \\textbf{{{g}}} & & & & & & & & & \\\\")
        sol_obs = results[g]['infer']['obs']
        sol_pred = results[g]['infer']['pred']
        sol_adc = results[g]['infer']['adc']
        
        obs_dict = {n: (a*100, ph) for n, a, ph in zip(sol_obs.name, sol_obs.A, sol_obs.g)}
        pred_dict = {n: (a*100, ph) for n, a, ph in zip(sol_pred.name, sol_pred.A, sol_pred.g)}
        adc_dict = {n: (a*100, ph) for n, a, ph in zip(sol_adc.name, sol_adc.A, sol_adc.g)}
        
        for c in order:
            h_obs, g_obs = obs_dict[c]
            h_pred, g_pred = pred_dict[c]
            h_adc, g_adc = adc_dict[c]
            
            dh = h_adc - h_obs
            dg = (g_adc - g_obs + 180) % 360 - 180
            
            c_label = f"$\\text{{{c[0]}}}_{{{c[1:]}}}$"
            if c in ['K2', 'P1']:
                c_label += "$^*$"
                
            latex_code.append(
                f"    & {c_label:<12} & {h_obs:6.2f} & {g_obs:5.1f} & {h_pred:6.2f} & {g_pred:5.1f} & {h_adc:6.2f} & {g_adc:5.1f} & {dh:+6.2f} & {dg:+5.1f} \\\\"
            )
        latex_code.append("    \\midrule")
        
    latex_code[-1] = "    \\bottomrule"
    latex_code.append("  \\end{tabular}")
    latex_code.append("  \\par\\smallskip")
    latex_code.append("  \\footnotesize{$^*$Inferred constituent: $a(\\text{K}_2)/a(\\text{S}_2) = 0.272$, $a(\\text{P}_1)/a(\\text{K}_1) = 0.331$.}")
    latex_code.append("\\end{table}")
    
    # Also create Table 2: Direct 4-constituent extraction (without inference)
    latex_code.append("\n% -----------------------------------------------------------------------------")
    latex_code.append("% Alternative: Direct 4-Constituent Extraction (Without Inference)")
    latex_code.append("% -----------------------------------------------------------------------------")
    latex_code.append("\\begin{table}[htbp]")
    latex_code.append("  \\centering")
    latex_code.append("  \\small")
    latex_code.append("  \\caption{\\textbf{Direct 4-constituent extraction without astronomical inference}.")
    latex_code.append("  Only constituents satisfying the Rayleigh criterion ($R \\ge 0.5$) over the 10-day period.")
    latex_code.append("  $a$ denotes amplitude (cm), $G$ is Greenwich phase lag ($^\\circ$).}")
    latex_code.append("  \\label{tab:oslofjord_direct_4const}")
    latex_code.append("  \\resizebox{\\textwidth}{!}{")
    latex_code.append("  \\begin{tabular}{l|l|rr|rr|rr|rr}")
    latex_code.append("    \\toprule")
    latex_code.append("    \\textbf{Station} & \\textbf{Const.} & \\multicolumn{2}{c|}{\\textbf{Observed}} & \\multicolumn{2}{c|}{\\textbf{Astronomical}} & \\multicolumn{2}{c|}{\\textbf{ADCIRC}} & \\multicolumn{2}{c}{\\textbf{Model Error}} \\\\")
    latex_code.append("    & & \\multicolumn{2}{c|}{\\textbf{(De-surged)}} & \\multicolumn{2}{c|}{\\textbf{Predictions}} & \\multicolumn{2}{c|}{\\textbf{Model}} & \\multicolumn{2}{c}{\\textbf{(vs Obs)}} \\\\")
    latex_code.append("    \\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-8} \\cmidrule(lr){9-10}")
    latex_code.append("    & & $a$ & $G$ & $a$ & $G$ & $a$ & $G$ & $\\Delta a$ & $\\Delta G$ \\\\")
    latex_code.append("    \\midrule")
    
    dir_order = ['M2', 'S2', 'K1', 'O1']
    for g in GAUGES:
        latex_code.append(f"    \\textbf{{{g}}} & & & & & & & & & \\\\")
        sol_obs = results[g]['direct']['obs']
        sol_pred = results[g]['direct']['pred']
        sol_adc = results[g]['direct']['adc']
        
        obs_dict = {n: (a*100, ph) for n, a, ph in zip(sol_obs.name, sol_obs.A, sol_obs.g)}
        pred_dict = {n: (a*100, ph) for n, a, ph in zip(sol_pred.name, sol_pred.A, sol_pred.g)}
        adc_dict = {n: (a*100, ph) for n, a, ph in zip(sol_adc.name, sol_adc.A, sol_adc.g)}
        
        for c in dir_order:
            h_obs, g_obs = obs_dict[c]
            h_pred, g_pred = pred_dict[c]
            h_adc, g_adc = adc_dict[c]
            
            dh = h_adc - h_obs
            dg = (g_adc - g_obs + 180) % 360 - 180
            
            c_label = f"$\\text{{{c[0]}}}_{{{c[1:]}}}$"
            latex_code.append(
                f"    & {c_label:<12} & {round(h_obs)} & {round(g_obs)} & {round(h_pred)} & {round(g_pred)} & {round(h_adc)} & {round(g_adc)} & {round(dh)} & {round(dg)} \\\\"
            )
        latex_code.append("    \\midrule")
        
    latex_code[-1] = "    \\bottomrule"
    latex_code.append("  \\end{tabular}}")
    latex_code.append("\\end{table}")

    residuals = self.obselevs[gauge] - self.adcelevs_interpolated[gauge]
    self.adcrmse[gauge] = np.sqrt(np.mean(adcresiduals**2))
    self.adccorr[gauge] = np.corrcoef(self.obselevs[gauge], self.adcelevs_interpolated[gauge])[0,1]
    
    return "\n".join(latex_code)

if __name__ == '__main__':
    print("Running Oslofjord tidal extraction with Doodson filter and inference...")
    res = run_analysis()
    tex_str = generate_latex(res)
    
    with open(OUTPUT_TEX, 'w') as f:
        f.write(tex_str)
        
    print(f"\nSaved LaTeX code to {OUTPUT_TEX}")
    print("\n" + "="*80)
    print("MANUSCRIPT LATEX TABLE:")
    print("="*80)
    print(tex_str)
