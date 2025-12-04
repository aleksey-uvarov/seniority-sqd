"""
Simple Color Palettes for Data Visualization
=============================================

Provides colormaps that transition from vibrant colors to grayscale.
- Green and Blue for 2-category plots (AVO binary variable)
- Green, Red, Blue, and Orange for 4-category plots (split_spins + AVO)

Usage:
------
    from colour_palettes import (
        # For 2 categories (AVO only)
        green_cmap, blue_cmap,
        
        # For 4 categories (split_spins + AVO)
        green_cmap, red_cmap, blue_cmap, orange_cmap,
        
        # Utility functions
        create_color_mapping
    )
"""

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb


# =============================================================================
# SIMPLE COLOR TO GRAYSCALE PALETTES
# =============================================================================

# Green: vibrant greens (for AVO=False)
green_palette = [
    '#00FF00',  # Bright lime green
    '#00E000',  # Bright green
    '#00C000',  # Medium-bright green
    '#00A000',  # Medium green
    '#008000',  # Dark green
    '#006000',  # Very dark green
]

# Blue: vibrant blues (for AVO=False)
blue_palette = [
    '#00BFFF',  # Bright sky blue
    '#00A0FF',  # Bright blue
    '#0080FF',  # Medium-bright blue
    '#0060D0',  # Medium blue
    '#0040A0',  # Dark blue
    '#002080',  # Very dark blue
]

# Red: vibrant reds (for AVO=True)
red_palette = [
    '#FF0000',  # Bright red
    '#E00000',  # Bright-medium red
    '#C00000',  # Medium red
    '#A00000',  # Dark red
    '#800000',  # Very dark red
    '#600000',  # Deep dark red
]

# Orange: vibrant oranges (for AVO=True)
orange_palette = [
    '#FF8000',  # Bright orange
    '#FF6000',  # Medium-bright orange
    '#E05000',  # Medium orange
    '#C04000',  # Dark orange
    '#A03000',  # Very dark orange
    '#802000',  # Deep dark orange
]

# Purple/Pink: for 4-color plots
purple_pink_palette = [
    '#FF00FF',  # Bright magenta
    '#E000E0',  # Bright purple
    '#C000C0',  # Medium purple
    '#A000A0',  # Dark purple
    '#800080',  # Very dark purple
    '#600060',  # Deep purple
]

# Greenish/Yellow: for 4-color plots
greenish_yellow_palette = [
    '#FFFF00',  # Bright yellow
    '#E0E000',  # Yellow-green
    '#C0C000',  # Olive
    '#A0A000',  # Dark olive
    '#808000',  # Very dark olive
    '#606000',  # Deep olive
]


# =============================================================================
# CONTINUOUS COLORMAP GENERATION
# =============================================================================

def _hex_to_rgb_normalized(hex_color):
    """Convert hex color to normalized RGB tuple (0-1 range)."""
    return to_rgb(hex_color)


def _create_smooth_cmap(colors, name, n_bins=256):
    """
    Create a smooth LinearSegmentedColormap from a list of hex colors.
    
    Parameters
    ----------
    colors : list of str
        Hex color codes to interpolate between
    name : str
        Name for the colormap
    n_bins : int
        Number of discrete colors in the map (higher = smoother)
    
    Returns
    -------
    LinearSegmentedColormap
        Matplotlib colormap that smoothly interpolates through the colors
    """
    rgb_colors = [_hex_to_rgb_normalized(c) for c in colors]
    return LinearSegmentedColormap.from_list(name, rgb_colors, N=n_bins)


# Create colormaps with vibrant color transitions
green_cmap = _create_smooth_cmap(green_palette, 'green_cmap')
blue_cmap = _create_smooth_cmap(blue_palette, 'blue_cmap')
red_cmap = _create_smooth_cmap(red_palette, 'red_cmap')
orange_cmap = _create_smooth_cmap(orange_palette, 'orange_cmap')
purple_pink_cmap = _create_smooth_cmap(purple_pink_palette, 'purple_pink_cmap')
greenish_yellow_cmap = _create_smooth_cmap(greenish_yellow_palette, 'greenish_yellow_cmap')


# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

def create_color_mapping(categories, palette):
    """
    Create a color mapping from categories to colors using a palette.
    
    Parameters
    ----------
    categories : list
        List of category values to map to colors
    palette : colormap, dict, or callable
        - If colormap: colors are sampled from the colormap
        - If dict: direct mapping from categories to colors
        - If callable: function that takes categories and returns color mapping dict
    
    Returns
    -------
    dict
        Mapping from categories to color values
    """
    if callable(palette) and not hasattr(palette, 'N'):
        # It's a function, call it with categories
        return palette(categories)
    elif isinstance(palette, dict):
        # It's already a dictionary mapping
        return palette
    else:
        # It's a colormap
        colors = palette(np.linspace(0, 1, len(categories)))
        return {cat: color for cat, color in zip(categories, colors)}


# =============================================================================
# QUICK REFERENCE
# =============================================================================

# For 2-category plots (AVO only):
#   - green_cmap for AVO=False
#   - blue_cmap for AVO=True

# For 4-category plots (split_spins + AVO):
#   - green_cmap for split_spins=True, AVO=False
#   - red_cmap for split_spins=True, AVO=True
#   - blue_cmap for split_spins=False, AVO=False
#   - orange_cmap for split_spins=False, AVO=True
