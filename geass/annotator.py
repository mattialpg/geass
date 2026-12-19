import os
from pathlib import Path
import numpy as np
import pandas as pd
from tqdm.auto import tqdm

from map4 import MAP4
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')


_cache_fp = {}
def calculate_fp(mol):
    key = ("map4_minhash", 1024)
    if key not in _cache_fp:
        calculator = MAP4(dimensions=1024)
        calculator.encoder.permutations_a = (
            calculator.encoder.permutations_a.astype(np.uint64)
        )
        calculator.encoder.permutations_b = (
            calculator.encoder.permutations_b.astype(np.uint64)
        )
        _cache_fp[key] = calculator
    calculator = _cache_fp[key]
    smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
    mol0 = Chem.MolFromSmiles(smiles)
    if mol0 is None:
        parser = Chem.SmilesParserParams()
        parser.sanitize = False
        mol0 = Chem.MolFromSmiles(smiles, parser)
    if mol0 is None:
        raise ValueError(f"Could not canonicalize MAP4 input: {smiles}")
    Chem.RemoveStereochemistry(mol0)
    shingles = calculator._calculate(mol0)
    # calculate() returns folded binary bits, not raw MinHash values.
    signature = calculator.encoder.from_molecular_shingling(shingles)
    return np.asarray(signature, dtype=np.uint32)


class AnnotationEngine:
    df_MRS = None
    _muid_by_inchikey = None
    _muid_ids = None

    @classmethod
    def load_resources(cls):
        if cls._muid_by_inchikey is not None:
            return

        package_data_dir = Path(__file__).resolve().parent / "resources"
        df_mrs = pd.read_pickle(package_data_dir / "MRS.pkl.xz")
        fp_path = package_data_dir / "MRS_map4_minhash.npz"
        if not fp_path.exists():
            print("Building the MRS MAP4 MinHash matrix once.", flush=True)
            fp_vectors = []
            smiles_values = df_mrs["ISOSMILES"]
            for row, smiles in enumerate(tqdm(
                smiles_values,
                total=len(smiles_values),
                desc="Building MAP4 MinHash matrix",
            )):
                mol = Chem.MolFromSmiles(smiles)
                if mol is None:
                    raise ValueError(f"Invalid MRS ISOSMILES at row {row}")
                fp_vectors.append(calculate_fp(mol))

            mrs_fps = np.stack(fp_vectors)
            fp_path.parent.mkdir(parents=True, exist_ok=True)
            temp_path = fp_path.with_name(
                f".{fp_path.stem}.{os.getpid()}.tmp.npz"
            )
            try:
                np.savez_compressed(temp_path, fp=mrs_fps)
                os.replace(temp_path, fp_path)
            finally:
                temp_path.unlink(missing_ok=True)
        else:
            with np.load(fp_path) as data:
                mrs_fps = data["fp"]

        if mrs_fps.shape != (len(df_mrs), 1024):
            raise ValueError(
                "MRS rows or MAP4 dimensions do not match "
                "MRS_map4_minhash.npz signatures"
            )

        df_mrs["FP"] = list(mrs_fps)
        cls.df_MRS = df_mrs
        cls.MRS_fps = mrs_fps
        cls._fp_mat = mrs_fps
        cls._num_atoms = df_mrs["Num_Atoms"].to_numpy()
        cls._muid_ids = df_mrs["ID"].to_numpy(dtype=object)
        cls._muid_by_inchikey = dict(
            zip(df_mrs["InChIKey"], df_mrs["ID"])
        )

    @classmethod
    def check_MRS(cls, inchikey):
        return cls._muid_by_inchikey.get(inchikey, "")

    @classmethod
    def find_similar(cls, q_mol):
        if cls._fp_mat is None:
            raise FileNotFoundError(
                "MAP4 MinHash signatures are missing in geass/resources."
            )

        # Computational shortcut; candidates differing by 6+ atoms virtually have sim = 0
        q_atoms = q_mol.GetNumHeavyAtoms()
        mask = np.abs(cls._num_atoms - q_atoms) < 6
        if not np.any(mask):
            return "", 0.0

        fp_q = calculate_fp(q_mol)

        cand = cls._fp_mat[mask]
        # Raw MinHash signatures estimate Jaccard by positional equality.
        sims = (cand == fp_q).mean(axis=1)

        best_idx_in_cand = int(np.argmax(sims))
        best_sim = float(sims[best_idx_in_cand])
        cand_idx = np.flatnonzero(mask)
        row_idx = cand_idx[best_idx_in_cand]

        return cls._muid_ids[row_idx], best_sim

    @classmethod
    def annotate_fragment(cls, mol, threshold):
        """Return fragment annotation data."""
        smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        inchikey = Chem.MolToInchiKey(mol) if "*" not in smiles else ""
        out = {"ISOSMILES": smiles,
               "InChIKey": inchikey,
               "MUID": "",
               "isNP": "Yes",
               "Annotation_status": "Direct",
               "Similarity": "1.0"}

        donor_by_smiles = {
            '*C': 'C00019',
            '*C(C)=O': 'C00024',
            '*CC=C(C)C': 'C00235',
            '*S(=O)(=O)O': 'C00053',
            '*P(=O)(O)O': 'C00002_1',
            '*P(=O)(O)OP(=O)(O)O': 'C00002_2',
            '*P(=O)(O)OP(=O)(O)OP(=O)(O)O': 'C00002_3',
        }
        if mol.HasProp("Tailoring_moiety") and smiles in donor_by_smiles:
            out["MUID"] = donor_by_smiles[smiles]
            out["Annotation_status"] = "Special"
            out["Reference_role"] = "donor"
            return out

        # Check MRS for an exact InChIKey match
        out["MUID"] = cls.check_MRS(inchikey) if inchikey else ""

        # If still not found, use model to find best match
        if out["MUID"] == '':
            if "*" not in smiles:
                out["MUID"], sim = cls.find_similar(mol)
                out["Annotation_status"] = "Similarity"
                out["Similarity"] = str(sim)
                if sim == 1:
                    out["isNP"] = "Yes"
                elif sim >= threshold:
                    out["isNP"] = "Similar"
                else:
                    out["MUID"] = inchikey
                    out["Similarity"] = "0.0"
                    out["isNP"] = "No"
                    out["Annotation_status"] = "None"
            else:
                out["MUID"] = ""
                out["Similarity"] = "0.0"
                out["isNP"] = "No"
                out["Annotation_status"] = "None"

        return out
