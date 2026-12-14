
import numpy as np
import SimpleITK as sitk
from pathlib import Path

# ============================================================
# INPUT
# ============================================================

phantom_path = Path("imgs/Phantom.mhd")
bolus_path = Path("imgs/Bolus.mhd")

output_dir = Path("imgs/bolus_water")
output_dir.mkdir(parents=True, exist_ok=True)

output_path = output_dir / "Phantom.mhd"

WATER_HU = 0

# ============================================================
# LETTURA PHANTOM E ROI BOLUS
# ============================================================

phantom = sitk.ReadImage(str(phantom_path))
bolus = sitk.ReadImage(str(bolus_path))

# Verifica della corrispondenza geometrica
if (
    phantom.GetSize() != bolus.GetSize()
    or not np.allclose(phantom.GetSpacing(), bolus.GetSpacing())
    or not np.allclose(phantom.GetOrigin(), bolus.GetOrigin())
    or not np.allclose(phantom.GetDirection(), bolus.GetDirection())
):
    raise ValueError(
        "Phantom e ROI Bolus non hanno la stessa geometria."
    )

phantom_arr = sitk.GetArrayFromImage(phantom)
bolus_arr = sitk.GetArrayFromImage(bolus)

# ============================================================
# IDENTIFICAZIONE DEI VOXEL DEL BOLUS
# ============================================================

bolus_mask = bolus_arr > 0

n_bolus = np.count_nonzero(bolus_mask)

if n_bolus == 0:
    raise ValueError("La ROI Bolus non contiene voxel.")

# ============================================================
# CONVERSIONE DI TUTTO IL BOLUS IN ACQUA
# ============================================================

phantom_new = phantom_arr.copy()

# Tutti i voxel appartenenti al bolus vengono impostati a 0 HU
phantom_new[bolus_mask] = WATER_HU

n_modified = np.count_nonzero(phantom_new != phantom_arr)

n_water_before = np.count_nonzero(
    phantom_arr[bolus_mask] == WATER_HU
)

n_water_after = np.count_nonzero(
    phantom_new[bolus_mask] == WATER_HU
)

# ============================================================
# VERIFICA DELLA MODIFICA
# ============================================================

assert np.array_equal(
    phantom_new[~bolus_mask],
    phantom_arr[~bolus_mask]
), "Sono stati modificati voxel esterni al bolus."

assert np.all(
    phantom_new[bolus_mask] == WATER_HU
), "Non tutti i voxel del bolus sono stati convertiti in acqua."

# ============================================================
# SALVATAGGIO DEL NUOVO PHANTOM
# ============================================================

phantom_out = sitk.GetImageFromArray(phantom_new)
phantom_out.CopyInformation(phantom)

sitk.WriteImage(phantom_out, str(output_path), False)

# ============================================================
# REPORT
# ============================================================

print("\n========== BOLUS TO WATER ==========")
print(f"Dimensioni phantom: {phantom.GetSize()}")
print(f"Spacing: {phantom.GetSpacing()}")
print(f"Voxel totali phantom: {phantom_arr.size}")
print(f"Voxel appartenenti al bolus: {n_bolus}")
print(f"Voxel gia a 0 HU: {n_water_before}")
print(f"Voxel effettivamente modificati: {n_modified}")
print(f"Voxel a 0 HU dopo la conversione: {n_water_after}")
print(f"Percentuale bolus a 0 HU: {100*n_water_after/n_bolus:.2f}%")

print("\nHU nel bolus prima della conversione:")
print(f"Min: {phantom_arr[bolus_mask].min()}")
print(f"Max: {phantom_arr[bolus_mask].max()}")
print(f"Media: {phantom_arr[bolus_mask].mean():.2f}")

print("\nHU nel bolus dopo la conversione:")
print(f"Min: {phantom_new[bolus_mask].min()}")
print(f"Max: {phantom_new[bolus_mask].max()}")
print(f"Media: {phantom_new[bolus_mask].mean():.2f}")

print("\nVoxel esterni al bolus: INVARIATI")
print(f"Phantom salvato in: {output_path}")
print("====================================\n")
