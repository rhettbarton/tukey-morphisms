import argparse
import numpy as np
import os
from tukey_morphisms.relation_generation import generate_unique_skeletons
from tukey_morphisms.classification import build_skeleton_characteristics
from tukey_morphisms.morphism_utils import morphism_from_AtoB
import pandas as pd
from tqdm import tqdm
import pickle

def main(usize: int, vsize: int, batch: int, outdir: str):
    os.makedirs(outdir, exist_ok=True)
    print(f"Generating skeleton forms for {usize}x{vsize} ...")
    uniq = generate_unique_skeletons(usize, vsize, batch=batch)
    print(f"Found {len(uniq)} unique skeleton matrices (by canonical content).")
    # Save skeletons
    with open(os.path.join(outdir, f"unique_skeletons_{usize}x{vsize}.pkl"), "wb") as f:
        pickle.dump(uniq, f)
    # Build characteristics
    print("Computing skeleton characteristics ...")
    sk_df = build_skeleton_characteristics(uniq)
    sk_df.to_csv(os.path.join(outdir, f"Skeleton_Characteristics_{usize}x{vsize}.csv"), index=False)

    n = len(uniq)
    # initialize morphism matrix with None/empty; we'll fill True/False
    morphism_matrix = np.full((n, n), None, dtype=object)

    print("Applying quick classification heuristics and explicit checks ...")
    # First pass simple rules by checking equality and trivial tests
    for i in range(n):
        for j in range(n):
            if i == j:
                morphism_matrix[i, j] = True
            else:
                # some cheap heuristics could be added here (dominance numbers) but to be safe, run morphism check
                morphism_matrix[i, j] = None

    # For remaining pairs, explicitly check morphism_from_AtoB (expensive)
    pairs_to_check = [(i,j) for i in range(n) for j in range(n) if morphism_matrix[i,j] is None]
    for (i,j) in tqdm(pairs_to_check):
        try:
            res = morphism_from_AtoB(uniq[i], uniq[j])
        except Exception as e:
            print(f"Error checking morphism {i}->{j}: {e}")
            res = False
        morphism_matrix[i,j] = bool(res)

    # Save morphism matrix CSV
    df_bool = pd.DataFrame(morphism_matrix.astype(bool))
    df_bool.to_csv(os.path.join(outdir, f"Morphisms_{usize}x{vsize}.csv"), index=False)
    print("Done. Outputs saved to", outdir)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--usize", type=int, default=5)
    parser.add_argument("--vsize", type=int, default=5)
    parser.add_argument("--batch", type=int, default=100000)
    parser.add_argument("--outdir", type=str, default="data/output")
    args = parser.parse_args()
    main(args.usize, args.vsize, args.batch, args.outdir)
