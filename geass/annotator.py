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
    key = ("map4", 1024)
    if key not in _cache_fp:
        _cache_fp[key] = MAP4(dimensions=1024)
    smiles0 = Chem.MolToSmiles(mol, isomericSmiles=False)
    mol0 = Chem.MolFromSmiles(smiles0)
    fp = _cache_fp[key].calculate(mol0)
    return np.asarray(fp)


class AnnotationEngine:
    df_MRS = None
    _muid_by_inchikey = None
    _muid_ids = None

    @classmethod
    def load_resources(cls):
        if cls._muid_by_inchikey is not None:
            return

        package_data_dir = Path(__file__).resolve().parent / "resources"
        data_dir = Path(os.environ.get("GEASS_DATA_DIR", package_data_dir))
        df_mrs = pd.read_pickle(package_data_dir / "MRS.pkl.xz")
        fp_path = data_dir / "MRS_map4.npz"
        if not fp_path.exists():
            print("Building the Metabolic Reference Space MAP4 matrix once.", flush=True)
            fp_vectors = []
            smiles_values = df_mrs["ISOSMILES"]
            for row, smiles in enumerate(tqdm(
                smiles_values,
                total=len(smiles_values),
                desc="Building MAP4 matrix",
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

        if len(df_mrs) != mrs_fps.shape[0]:
            raise ValueError("MRS rows do not match MRS_map4.npz fingerprints")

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
                "MAP4 reference fingerprints are missing. Set GEASS_DATA_DIR "
                "to a directory containing MRS_map4.npz."
            )

        q_atoms = q_mol.GetNumHeavyAtoms()
        mask = np.abs(cls._num_atoms - q_atoms) < 6
        if not np.any(mask):
            return "", 0.0

        fp_q = calculate_fp(q_mol)

        cand = cls._fp_mat[mask]
        sims = (cand == fp_q).mean(axis=1)

        best_idx_in_cand = int(np.argmax(sims))
        best_sim = float(sims[best_idx_in_cand])
        cand_idx = np.flatnonzero(mask)
        row_idx = cand_idx[best_idx_in_cand]

        return cls._muid_ids[row_idx], round(best_sim, 2)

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

        # Hard-coded special fragments
        special = {
            'C': 'C00019',
            '*C(C)=O': 'C00024',
            '*OS(=O)(=O)O': 'C00053',
            '*OP(=O)(O)O': 'C00002',
            '*OP(=O)(O)OP(=O)(O)O': 'C00002',
            '*OP(=O)(O)OP(=O)(O)OP(=O)(O)O': 'C00002',
        }
        if smiles in special:
            out["MUID"] = special[smiles]
            out["Annotation_status"] = "Special"
            return out

        # Check MRS for an exact InChIKey match
        out["MUID"] = cls.check_MRS(inchikey)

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
