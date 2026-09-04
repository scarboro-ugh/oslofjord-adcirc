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
    
    plt.show()

def main():
    """Main function to run the tide harmonic analysis."""
    # Parse the XML file
    otimes, owater_levels, olatitude, olongitude, olocation_name = parse_tideapi_xml('oslo.xml')
    vtimes, vwater_levels, vlatitude, vlongitude, vlocation_name = parse_tideapi_xml('viker.xml')
    ctimes, cwater_levels, clatitude, clongitude, clocation_name = parse_tideapi_xml('oscarsborg.xml')
    
    owater_levels = owater_levels - owater_levels.mean()
    vwater_levels = vwater_levels - vwater_levels.mean()
    cwater_levels = cwater_levels - cwater_levels.mean()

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

