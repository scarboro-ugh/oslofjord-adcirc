"""
Tide Harmonic Analysis Script

This script reads tide data from tideapi.xml, performs harmonic analysis
using pytide with the major 8 constituents, and plots the reconstructed
tide signal alongside the observations.
"""

import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from datetime import datetime
import pytide

def parse_tideapi_xml(filename):
    """
    Parse the tideapi.xml file and extract water level observations.
    
    Parameters:
    -----------
    filename : str
        Path to the tideapi.xml file
    
    Returns:
    --------
    times : numpy array
        Array of datetime objects
    water_levels : numpy array
        Array of water level values in cm
    latitude : float
        Latitude of the location
    longitude : float
        Longitude of the location
    location_name : str
        Name of the location
    """
    print(f"Parsing {filename}...")
    tree = ET.parse(filename)
    root = tree.getroot()
    
    # Extract location information
    location_elem = root.find('.//location')
    latitude = float(location_elem.get('latitude'))
    longitude = float(location_elem.get('longitude'))
    location_name = location_elem.get('name')
    
    print(f"Location: {location_name}")
    print(f"Coordinates: {latitude}°N, {longitude}°E")
    
    # Extract water level data
    times = []
    water_levels = []
    
    # Find all waterlevel elements with flag="obs"
    for waterlevel in root.findall('.//waterlevel[@flag="obs"]'):
        time_str = waterlevel.get('time')
        value = float(waterlevel.get('value'))
        
        # Parse the time string (handles timezone)
        # Format: "2025-01-01T00:00:00+01:00"
        # datetime.fromisoformat handles ISO format with timezone
        dt = datetime.fromisoformat(time_str)
        times.append(dt)
        water_levels.append(value)
    
    times = np.array(times)
    water_levels = np.array(water_levels)
    
    print(f"Extracted {len(times)} observations")
    print(f"Time range: {times[0]} to {times[-1]}")
    print(f"Water level range: {water_levels.min():.1f} to {water_levels.max():.1f} cm")
    
    return times, water_levels, latitude, longitude, location_name

def perform_harmonic_analysis(times, water_levels, latitude, longitude):
    """
    Perform harmonic analysis using pytide with different constituent sets.
    
    Parameters:
    -----------
    times : numpy array
        Array of datetime objects
    water_levels : numpy array
        Array of water level values in cm
    latitude : float
        Latitude of the location
    longitude : float
        Longitude of the location
    
    Returns:
    --------
    results : dict
        Dictionary with keys:
        - 'major8': Major 8 constituents only
        - 'major8_longterm': Major 8 + long term (Z0, Sa, Ssa)
        - 'major8_longterm_astronomical': Major 8 + long term + astronomical
        - 'all': All available constituents
    """
    print("\nPerforming harmonic analysis with pytide...")
    
    # Convert water levels from cm to meters (pytide works in meters)
    water_levels_m = water_levels / 100.0
    
    # Convert times to pandas Timestamp for easier handling
    times_pd = pd.to_datetime(times, utc=True)
    times_np64 = times_pd.values.astype("datetime64")
    
    # Define constituent sets
    major_constituents = ['M2', 'S2', 'N2', 'K2', 'K1', 'O1', 'P1', 'Q1']
    fjordos_constituents = ['M2','S2','N2','K1','O1','Q1','M4','MS4','MN4']
    all_constituents = ['M2','S2','N2','K2','K1','O1','P1','Q1','Mf','Mm','M4','MS4','MN4','2N2','S1']
    
    results = {}
    
    # 1. Major 8 only
    print("Computing: Major 8 constituents only...")
    wt_major8 = pytide.WaveTable(major_constituents)
    f, vu = wt_major8.compute_nodal_modulations(times_np64)
    w = wt_major8.harmonic_analysis(water_levels_m, f, vu)
    hp_major8 = wt_major8.tide_from_tide_series(times_np64, w)
    results['major8'] = hp_major8 * 100.0  # Convert to cm
    
    # 2. FjordOs
    print("Computing: FjordOs constituents...")
    wt_fjordos = pytide.WaveTable(fjordos_constituents)
    f, vu = wt_fjordos.compute_nodal_modulations(times_np64)
    w = wt_fjordos.harmonic_analysis(water_levels_m, f, vu)
    hp_fjordos = wt_fjordos.tide_from_tide_series(times_np64, w)
    results['fjordos'] = hp_fjordos * 100.0  # Convert to cm
    
    # 3. All constituents (use comprehensive list of available constituents)
    print("Computing: All constituents...")
    wt_all = pytide.WaveTable(all_constituents)
    f, vu = wt_all.compute_nodal_modulations(times_np64)
    w = wt_all.harmonic_analysis(water_levels_m, f, vu)
    hp_all = wt_all.tide_from_tide_series(times_np64, w)
    results['all'] = hp_all * 100.0  # Convert to cm
    
    print("Harmonic analysis completed")
    
    return results

def plot_results(times, results, location_name):
    """
    Plot the four different tide reconstructions.
    
    Parameters:
    -----------
    times : numpy array
        Array of datetime objects
    results : dict
        Dictionary with keys:
        'major8', 'fjordos', 'all'
    location_name : str
        Name of the location
    """
    print("\nGenerating plot...")
    
    fig, ax = plt.subplots(figsize=(14, 8))
    
    # Plot the four curves
    ax.plot(times, results['major8'], 'b-', linewidth=2, alpha=0.8, 
            label='Major 8 only')
    ax.plot(times, results['fjordos'], 'g-', linewidth=2, alpha=0.8, 
            label='FjordOs terms')
    ax.plot(times, results['all'], 'm-', linewidth=2, alpha=0.8, 
            label='All Constituents')
    
    ax.set_xlabel('Time', fontsize=12)
    ax.set_ylabel('Water Level (cm)', fontsize=12)
    ax.set_title(f'Tide Analysis: {location_name}\nReconstructed Signals with Different Constituent Sets', 
                 fontsize=14, fontweight='bold')
    ax.legend(loc='best', fontsize=11)
    ax.grid(True, alpha=0.3)
    
    # Format x-axis dates
    fig.autofmt_xdate()
    
    plt.tight_layout()
    
    # Save the plot
    output_filename = f'tide_analysis_{location_name.replace(" ", "_")}.png'
    plt.savefig(output_filename, dpi=300, bbox_inches='tight')
    print(f"Plot saved as: {output_filename}")
    
    #plt.show()

def main():
    """Main function to run the tide harmonic analysis."""
    # Parse the XML file
    times, water_levels, latitude, longitude, location_name = parse_tideapi_xml('viker.xml')
    
    water_levels = water_levels - water_levels.mean()

    # Perform harmonic analysis
    results = perform_harmonic_analysis(times, water_levels, latitude, longitude)
    
    # Calculate statistics for each reconstruction
    print(f"\nStatistics:")
    for key, reconstructed in results.items():
        residuals = water_levels - reconstructed
        rmse = np.sqrt(np.mean(residuals**2))
        mean_recon = np.mean(reconstructed)
        corr = np.corrcoef(water_levels, reconstructed)[0,1]
        print(f"\n{key.replace('_', ' ').title()}:")
        print(f"  RMSE: {rmse:.2f} cm")
        print(f"  Mean: {mean_recon:.2f} cm")
        print(f"  Correlation: {corr:.4f}")
    
    # Plot results
    plot_results(times, results, location_name)
    
    print("\nAnalysis complete!")

if __name__ == "__main__":
    main()

