import datetime
import pickle
import matplotlib.pyplot as plt
from hedpy.flashtools.utils import load_time_series, get_times_ns
from hedpy.flashtools.compute import compute
from hedpy.flashtools import utils
from hedpy.utils import get_closest
from hedpy.flashtools.plotting import place_object_text
import os


import numpy as np
times = np.array([4, 5])
os.environ["XLA_FLAGS"] = f'--xla_force_host_platform_device_count={len(times)}'

import jax.numpy as jnp
from jax import vmap, pmap
import jax
utils.set_object_grandparent_dir("/Users/johan/Documents/research/flash_analysis/objects")
from jax_batching import vmap_chunked
import yaml
jax.config.update("jax_enable_x64", True)
print(jax.devices())
print(jax.devices('cpu'))

############################ calculate emission
# obj = 863 # colliding jets
obj = 879 # single jet


ts = load_time_series(obj, hdf5_extension="plt_cnt")
variables = utils.parse_params_file(obj)

def find_starting_object_number(objects_dir, init_str="objects_"):
    ending_objects = []
    if not os.listdir(objects_dir):
        return 1
    for path in os.listdir(objects_dir):
        if os.path.isdir(os.path.join(objects_dir, path)) and path.startswith(init_str):
            ending_objects.append(int(path.split("_")[1]))
    starting_object_number = max(ending_objects) + 1
    return starting_object_number

run = find_starting_object_number("./_runs", init_str="run_")
now = datetime.datetime.now()
run_dir = f"_runs/run_000{run}___obj_{obj}___{now.strftime('%Y-%m-%d_%H:%M:%S')}"
os.mkdir(run_dir)

n_pixels_u = 32
n_pixels_v = 32
chunk_size_u = 4
chunk_size_v = 4
transmission_case = "case005.txt" # Be, 25um

tcc_to_detector = 38
magnification = 1.5
pinhole_radius = 0.0025

u_basis = jnp.array([0, 0, 1])
u_weights = jnp.linspace(-0.15, 0.15, n_pixels_u)
# for colliding jet
# v_weights = jnp.linspace(-0.5, 0.2, n_pixels_v)
# for single jet
v_weights = jnp.linspace(0.13, 0.5, n_pixels_v)

theta_from_visrad_deg = 63.44
use_gaunt_factor = False
theta_from_visrad = jnp.deg2rad(theta_from_visrad_deg)
detector_shift = jnp.array([
    tcc_to_detector * jnp.sin(theta_from_visrad),
    tcc_to_detector * jnp.cos(theta_from_visrad),
    0
])

settings = {
    "notes": "",
    "obj": obj,
    "n_pixels": [n_pixels_u, n_pixels_v],
    "FLASH_settings": {
        "source_grid": [variables[f'nblock{axis}'] * 16 * 2**variables['lrefine_max'] for axis in ['x', 'y', 'z']],
        "eos": variables['eos_targTableFile'],
        "Biermann battery": variables['use_biermann'],
    },
    "tcc_to_detector": tcc_to_detector,
    "magnification": magnification,
    "theta_from_positive_vertical_deg": theta_from_visrad_deg,
    "u_lims": [float(u_weights.min()), float(u_weights.max())],
    "v_lims": [float(v_weights.min()), float(v_weights.max())],
    "detector_center_location": detector_shift.tolist(),
    "pinhole_radius": pinhole_radius,
    "inputted_time": times.tolist(),
    "actual_times": get_closest(get_times_ns(ts=ts), times).tolist(),
    "chunk_size": [chunk_size_u, chunk_size_v],
    "transmission_case": transmission_case,
    "with_gaunt_factor": use_gaunt_factor,
}
with open(run_dir + "/settings.yaml", 'w') as file:
    yaml.dump(settings, file, default_flow_style=False, sort_keys=False)

with open(transmission_case) as f:
    lines = list(f)
    metadata = lines.pop(0).split()
    keys = lines.pop(0).split()
    transmission_data = jnp.array([[float(val) for val in line.split()] for line in lines])

with open("MCP_response.pkl", "rb") as f:
    MCP_data = pickle.load(f)
# epsilon = transmission_data[:, 0]

coords = compute(["x", "y", "z", "y_FLASH"], obj, time_ns=0, ts=ts)

time_indices = get_closest(get_times_ns(ts=ts), times)
if isinstance(time_indices, int):
    time_indices = [time_indices]
data = np.array([compute(["nele", "T_e", "nion", "targ", "Z_bar"], obj, time_ind=time_ind, ts=ts) for time_ind in time_indices])

# cylinder of density/temperature
# thickness = 4.7695
# cylinder = (jnp.sqrt(coords["x"]["data"]**2 + coords["z"]["data"]**2) < (thickness * 2)) & (abs(coords["y"]["data"]) < thickness)
# data[1]["Z_bar"]["data"] = np.full(data[1]["Z_bar"]["data"].shape, 1.0)
# data[1]["T_e"]["data"] = np.full(data[1]["T_e"]["data"].shape, 2000.0)
# data[1]["nion"]["data"] = np.full(data[1]["nion"]["data"].shape, 1e20/7)
# data[1]["nele"]["data"] = np.full(data[1]["nele"]["data"].shape, 1e20)

# data[1]["Z_bar"]["data"] = jnp.where(cylinder, data[1]["Z_bar"]["data"], 0)


# for yind, y in enumerate(coords["y"]["data"]):
#     if abs(y) > 0.03:
#         data[2]["T_e"]["data"][:, yind] *= 2
# cond = (abs(coords["y_FLASH"]["data"]) > 0.07) & (abs(coords["y_FLASH"]["data"]) < 0.25)
# data[1]["nele"]["data"] = np.where(cond, data[1]["nele"]["data"] * 4, data[1]["nele"]["data"])
# data[2]["T_e"]["data"] = np.where(cond, data[2]["T_e"]["data"] * 4, data[2]["T_e"]["data"])
time_indices = jnp.array(time_indices)
nele = jnp.array([data[i]["nele"]["data"] for i in range(len(data))])
T_e = jnp.array([data[i]["T_e"]["data"] for i in range(len(data))])
nion = jnp.array([data[i]["nion"]["data"] for i in range(len(data))])
targ = jnp.array([data[i]["targ"]["data"] for i in range(len(data))])
Z_bar = jnp.array([data[i]["Z_bar"]["data"] for i in range(len(data))])

def emission(itime):
    photon_energy = transmission_data[:, 0]
    transmission = transmission_data[:, 1]
    photon_energy_mask = photon_energy <= 10000
    eps = jnp.where(photon_energy_mask, photon_energy, 0)[:, None, None, None]
    trans = jnp.where(photon_energy_mask, transmission, 0)[:, None, None, None]
    film_response = jnp.where(photon_energy_mask, MCP_data["response"], 0)[:, None, None, None]
    if use_gaunt_factor:
        j_ff = 2 * 10 ** -32 *  Z_bar[itime] ** 2 * nion[itime] * nele[itime] * jnp.exp(-eps / T_e[itime]) / jnp.sqrt(eps) * targ[itime]
    else:
        j_ff = 2 * 10 ** -32 *  Z_bar[itime] ** 2 * nion[itime] * nele[itime] * jnp.exp(-eps / T_e[itime]) / jnp.sqrt(T_e[itime]) * targ[itime]
    j_ff *= trans
    j_ff *= film_response
    j_ff = jnp.trapezoid(j_ff, axis=0)
    return j_ff


# data = compute(["nele", "T_e", "nion", "targ", "Z_bar"], obj, time_ns=time, ts=ts)

# eps = epsilon[:, None, None, None]
# transmission = transmission_data[:, 1][:, None, None, None]
# j_ff = 2 * 10 ** -32 * data["Z_bar"]["data"] ** 2 * data["nion"]["data"] * data["nele"]["data"] * jnp.exp(-eps / data["T_e"]["data"]) / jnp.sqrt(data["T_e"]["data"]) * data["targ"]["data"]
# j_ff *= transmission
# j_ff = jnp.trapezoid(j_ff, axis=0)


############################# detector

tcc_to_pinhole = tcc_to_detector / (magnification + 1)
pinhole_to_detector = tcc_to_detector - tcc_to_pinhole

n = detector_shift / jnp.linalg.norm(detector_shift)

v_basis = jnp.cross(n, u_basis)
# v_basis = jnp.cross(u_basis, n)

x = coords["x"]["data"]
y = coords["y"]["data"]
z = coords["z"]["data"]

X, Y, Z = jnp.meshgrid(x, y, z, indexing='ij') # each of shape (128, 128, 128)
U, V = jnp.meshgrid(u_weights, v_weights, indexing='ij')

P_det = detector_shift[None, None, :] + U[:, :, None] * u_basis[None, None, :] + V[:, :, None] * v_basis[None, None, :] # shape (40, 40, 3) at this point
P_source = jnp.stack([X, Y, Z], axis=-1)


center = P_det[len(u_weights) // 2, len(v_weights) // 2, :]
pinhole_center = center - pinhole_to_detector * n


def body(idet, jdet, itime):
    j_ff = emission(itime)
    R = P_det[idet, jdet] - P_source # (128, 128, 128, 3)
    d = jnp.linalg.norm(R, axis=-1) # shape (128, 128, 128)
    if pinhole_radius:
        t = jnp.dot(pinhole_center - P_source, n) / jnp.tensordot(R, n, axes=([-1],[0])) # ()
        R_at_pinhole = P_source + t[..., None] * R
        # cos_theta = jnp.tensordot(R, n, axes=([-1],[0])) / d
        j_ff_at_pixel = jnp.where(
            jnp.linalg.norm(R_at_pinhole - pinhole_center[None, None, None, :], axis=-1) > pinhole_radius, 
            0, 
            j_ff / d**2
        ).sum()
    else:
        j_ff_at_pixel = (j_ff / d**2).sum()
    return j_ff_at_pixel


f = pmap(
    vmap_chunked(
        vmap_chunked(body, in_axes=(None, 0, None), chunk_size=chunk_size_u), 
        in_axes=(0, None, None), chunk_size=chunk_size_v
    ), 
    in_axes=(None, None, 0), 
    devices=jax.devices('cpu')
)

j_ff_detector = f(jnp.arange(n_pixels_u), jnp.arange(n_pixels_v), jnp.arange(len(times)))
jax.debug.print("j_ff_detector shape: {x}", x=j_ff_detector.shape)

with open(f"{run_dir}/synth_emission___{run_dir.split('/')[-1]}.pkl", "wb") as f:
    pickle.dump({"j_ff": j_ff_detector, "x": u_weights, "y": v_weights, "inputted_time": times, "obj": obj}, f)

