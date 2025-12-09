#!/usr/bin/env python3
"""Quick test of the SQD processing script."""

import sys
from pathlib import Path

# Add experiments directory to path
sys.path.insert(0, str(Path(__file__).parent))

from process_sqd_samples import (
    parse_sqd_filename,
    sqd_matchmaker,
    sqd_couples_therapist,
    augment_sqd_configs
)

def test_filename_parsing():
    """Test that we can parse SQD filenames correctly."""
    print("Testing filename parsing...")
    
    test_cases = [
        "sampled_sds_sqd_reps_1_shots_1000_N2_2A_1",
        "sampled_sds_sqd_reps_2_shots_10000_N2_2A_3",
        "sampled_sds_sqd_reps_3_shots_1000000_N2_2A_5",
        "sampled_sds_N2_2A_10o10e_FCIDUMP_reps1_shots1000.txt",
    ]
    
    for filename in test_cases:
        config = parse_sqd_filename(filename)
        print(f"  {filename}")
        print(f"    reps={config.get('reps', '?')}, shots={config.get('shots', '?')}, molecule={config.get('molecule_name', '?')}")
    print("✓ Filename parsing test complete\n")


def test_matchmaker():
    """Test matchmaker on actual files."""
    print("Testing matchmaker...")
    
    sd_dir = "/workspace/experiments/new_stretch_distance/sampled_sds_sqd"
    molecule = "/workspace/hamiltonians/N2_2A_10o10e_FCIDUMP"
    
    if not Path(sd_dir).exists():
        print(f"⚠️  Directory not found: {sd_dir}")
        print("Skipping matchmaker test\n")
        return
    
    couples = sqd_matchmaker(sd_dir, molecule)
    print(f"✓ Found {len(couples)} SD files\n")
    
    if couples:
        print("Sample matches:")
        for config, path in couples[:3]:
            print(f"  - reps={config['reps']}, shots={config['shots']}: {path.name}")
    
    return couples


def test_therapist(couples):
    """Test couples therapist."""
    if not couples:
        print("⚠️  No couples to test, skipping therapist test\n")
        return
    
    print("\nTesting couples therapist...")
    base_configs = sqd_couples_therapist(couples)
    print(f"✓ Created {len(base_configs)} base configs\n")
    
    if base_configs:
        print("Sample config:")
        print(f"  {base_configs[0]}")
    
    return base_configs


def test_augmentation(base_configs):
    """Test config augmentation."""
    if not base_configs:
        print("⚠️  No base configs to test, skipping augmentation test\n")
        return
    
    print("\nTesting config augmentation...")
    
    processing_params = {
        'split_spins': [True, False],
        'enrich_samples': [False]
    }
    
    # Just test with first 2 base configs to keep output manageable
    augmented = augment_sqd_configs(base_configs[:2], processing_params)
    print(f"✓ Generated {len(augmented)} augmented configs from 2 base configs\n")
    
    if augmented:
        print("Sample augmented configs:")
        for config in augmented[:4]:
            print(f"  - reps={config['reps']}, shots={config['shots']}, split_spins={config['split_spins']}")


if __name__ == "__main__":
    print("="*60)
    print("SQD Processing Script Test")
    print("="*60 + "\n")
    
    test_filename_parsing()
    couples = test_matchmaker()
    
    if couples:
        base_configs = test_therapist(couples)
        if base_configs:
            test_augmentation(base_configs)
    
    print("\n" + "="*60)
    print("All tests complete!")
    print("="*60)
