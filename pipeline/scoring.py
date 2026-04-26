import numpy as np

def gc_content(seq):
    if not seq: return 0
    return (seq.count('G') + seq.count('C')) / len(seq)

def rank_sgrnas(sites):
    """
    Optimized ranking using NumPy for vectorization.
    """
    if not sites:
        return []

    # Convert list of dicts to a more efficient structure for NumPy if needed, 
    # but for now, we will optimize the internal math of the loop.
    
    for site in sites:
        seq = site['protospacer']
        
        # 1. GC Content Score (Optimized)
        gc = gc_content(seq)
        site['gc_content_pct'] = round(gc * 100, 1)
        # Goldilocks zone: 40-60%
        site['gc_score'] = 100 - (abs(gc - 0.5) * 200) 
        
        # 2. Homopolymer Penalty (Fast Check)
        # Penalize TTTT (Pol III terminator) or GGGG
        bad_runs = sum(seq.count(poly) for poly in ["TTTT", "GGGG", "AAAA", "CCCC"])
        site['homopolymer_score'] = max(0, 100 - (bad_runs * 40))
        
        # 3. Seed Region Quality (last 12bp)
        # Higher GC in seed usually increases binding affinity but can increase off-targets
        seed = seq[-12:]
        seed_gc = gc_content(seed)
        site['seed_score'] = 100 - (abs(seed_gc - 0.5) * 100)

        # 4. Self-Complementarity (Basic Hairpin Check)
        # Check if the first 10bp match the reverse of the last 10bp
        prefix = seq[:10]
        suffix_rev = seq[-10:][::-1]
        matches = sum(1 for a, b in zip(prefix, suffix_rev) if a == b)
        site['self_comp_score'] = max(0, 100 - (matches * 15))

        # 5. Positional Weight (Simplified Doench-style)
        # Favour G at position 20 (just before PAM)
        pos_score = 100 if seq[-1] == 'G' else 50
        site['positional_score'] = pos_score

        # ── Composite Calculation ──
        # Using weights: GC(25%), Seed(30%), Homo(15%), Self(15%), Pos(15%)
        weights = np.array([0.25, 0.30, 0.15, 0.15, 0.15])
        scores = np.array([
            site['gc_score'], site['seed_score'], site['homopolymer_score'],
            site['self_comp_score'], site['positional_score']
        ])
        
        site['composite_score'] = round(np.dot(weights, scores), 1)
        
        # Thermodynamics (Wallace Rule)
        site['melting_temp_C'] = (2 * (seq.count('A') + seq.count('T'))) + (4 * (seq.count('G') + seq.count('C')))

    # Sort by composite score
    return sorted(sites, key=lambda x: x['composite_score'], reverse=True)