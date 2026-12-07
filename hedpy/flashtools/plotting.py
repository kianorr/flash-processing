import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.animation import FuncAnimation
import numpy as np
import warnings
from hedpy.flashtools.utils import get_closest, load_laser_profile, load_time_series, parse_params_file, get_FLASH_basis
from hedpy.flashtools.compute import compute, data_index


def plot_1d(
    name,
    data,
    ax,
    # maybe I should be doing
    # xslice=None,
    # yslice=None,
    # zslice=None,
    # or make slice_of a list
    slice_of_value=None,
    slice_of=None,
    x_range=None,
    y_range=None,
    z_offset=0,
    reverse_axis=False,
    title=False,
    label="",
    conversion=None,
    return_data=False,
    normalize=False,
    **kwargs,
):
    """Plot slice of 2d data or all of 1d data.

    Parameters
    ----------
    name: str
        name of desired plot quantity.
    data: dict
        dictionary of data obtained from compute()
    ax: matplotlib.axes.Axes
        matplotlib axis object. ax will retain whatever is altered in this function.
    """
    data_nd = data[name]["data"].squeeze()
    obj = data[name]["object_id"]
    time = data[name]["time_ns"]

    basis = list(get_FLASH_basis(obj))

    coordinates = [basis[i] for i in data_index[name]["coordinate_indices"]]
    axis_ind_map = {coord: i for i, coord in enumerate(coordinates)}

    should_slice_data = np.all([slice_of_value, slice_of])
    if (slice_of is None) != (slice_of_value is None):
        raise ValueError(
            "Both 'slice_of' and 'slice_of_value' must be provided together or not at all."
        )
    if not should_slice_data and data_nd.ndim > 1:
        raise ValueError("Must provide a slice in r or z for 2D data.")
    elif should_slice_data and data_nd.ndim == 1:
        raise ValueError(
            f"Data is already 1D so {slice_of_value} and {slice_of} are not necessary."
        )

    allowed_kwargs = ["log"]
    for kwarg in kwargs:
        if kwarg not in allowed_kwargs:
            warnings.warn(f"Inputted kwarg {kwarg} not in known kwargs.")

    log = kwargs.pop("log", data_index[name]["log"])
    for coord in coordinates:
        if coord not in data:
            data = compute(coord, obj, data=data, time_ns=0)

    if conversion is not None:
        assert "convert" in conversion and "units" in conversion
        data_nd = conversion["convert"](data_nd)
        data_units = conversion["units"]
    else:
        data_units = data_index[name]["units"]
    if log:
        data_nd = np.log10(data_nd)

    # reverse array in z (y in xyz) because target is at the top in FLASH
    axis_to_reverse = basis[1]
    if axis_to_reverse in axis_ind_map and reverse_axis:
        z_spacing = np.diff(data[axis_to_reverse]["data"])
        if not np.allclose(z_spacing, z_spacing[0], atol=1e-10):
            raise NotImplementedError("z is not uniformly spaced.")
        data_nd = np.flip(data_nd, axis=axis_ind_map[axis_to_reverse])

    # No offset if axis is r
    offset = lambda coord_name: (0 if coord_name == basis[0] else z_offset)

    if should_slice_data:
        slice_of_index = axis_ind_map.pop(slice_of)

        # take slice after applying offset and reversing z axis ...
        # should probably use distance from target
        spatial_slice_ind = get_closest(
            data[slice_of]["data"] + offset(slice_of), slice_of_value
        )
        s = [slice(None), slice(None)]
        s[slice_of_index] = slice(spatial_slice_ind, spatial_slice_ind + 1)
        data_1d = data_nd[*s].squeeze()

    else:
        data_1d = data_nd.copy()

    xaxis_name = axis_ind_map.popitem()[0]
    assert not axis_ind_map

    x_axis = data[xaxis_name]["data"] + offset(xaxis_name)

    if x_range is None:
        x_range = [np.min(x_axis), np.max(x_axis)]
    if y_range is None:
        y_range = [np.min(data_1d), np.max(data_1d)]
    x_mask = (x_axis >= x_range[0]) & (x_axis <= x_range[1])
    y_mask = (data_1d >= y_range[0]) & (data_1d <= y_range[1])
    x_axis = x_axis[x_mask & y_mask]
    data_1d = data_1d[x_mask & y_mask]
    if normalize:
        data_1d /= np.max(data_1d)
    yaxis_label = (
        f"log({data_index[name]['label']})" if log else data_index[name]["label"]
    )
    ax.set_xlabel(f"{xaxis_name} [{data_index[xaxis_name]['units']}]", fontsize=15)
    ax.set_ylabel(f"{yaxis_label} [{data_units}]", fontsize=15)
    if title:
        t1 = f"t = {np.round(time, 3)} ns"
        t2 = (
            f" {slice_of} = {slice_of_value} {data_index[slice_of]['units']}"
            if should_slice_data
            else ""
        )
        t = t1 + t2
        ax.set_title(t, fontsize=15)
    obj_text = f"(obj {obj})"
    label = str(label) + rf" $^{{\text{{{obj_text}}}}}$"
    ax.plot(x_axis, data_1d, label=label, **kwargs)

    if return_data:
        return {"x_axis": x_axis, "y_axis": data_1d.squeeze()}


def plot_2d(
    name,
    data,
    ax,
    xaxis_range=None,
    yaxis_range=None,
    yaxis_offset=0,
    conversion=None,
    return_data=False,
    target_loc="top",
    cbar=False,
    title=False,
    axislabels=False,
    object_text=True,
    reflect_across_vertical=None,
    xaxis_name=None,
    yaxis_name=None,
    slice_of=None,
    slice_of_value=None,
    only_target=False,
    **kwargs,
):
    """Plots 2d data.

    Parameters
    ----------
    name: str
        name of data in data dictionary
    data: dict
        dictionary of data
    ax: matplotlib.axes.Axes
        axis to plot on
    cbar: bool
        whether to include colorbar
    conversion: function
        function to convert data before plotting
    kwargs: dict
        Allowed kwargs are log, data_plot_lims. The rest go to imshow.
    """
    obj = data[name]["object_id"]
    time = data[name]["time_ns"]
    data_nd = data[name]["data"].squeeze()

    coordinates = list(get_FLASH_basis(obj))
    if "p" in coordinates:
        coordinates[coordinates.index("p")] = "third_coord_FLASH"
    axis_ind_map = {coord: i for i, coord in enumerate(coordinates)}
    other = compute([*coordinates, "targ"], obj, time)
    
    if data_nd.ndim == 1:
        raise ValueError(f"Need data of 2 dimensions, got {data_2d.ndim}.")
    elif data_nd.ndim > 2:
        slice_of_index = axis_ind_map.pop(slice_of)
        spatial_slice_ind = get_closest(
            data[slice_of]["data"], slice_of_value
        )
        s = [slice(None), slice(None), slice(None)]
        s[slice_of_index] = slice(spatial_slice_ind, spatial_slice_ind + 1)
        data_2d = data_nd[*s].squeeze()
    else:
        data_2d = data_nd.copy()

    allowed_kwargs = ["data_plot_lims", "log"]
    for kwarg in kwargs:
        if kwarg not in allowed_kwargs:
            warnings.warn(f"Inputted kwarg {kwarg} not in known kwargs.")
    log = kwargs.pop("log", data_index[name]["log"])
    data_plot_lims = kwargs.pop(
        "data_plot_lims",
        data_index[name].get("data_plot_lims", None),
    )

    for coord in coordinates:
        if coord not in data:
            data = compute(coord, obj, 0, data=data)
    if xaxis_name is None:
        xaxis_name = coordinates[0]
    if yaxis_name is None:
        yaxis_name = coordinates[1]
    y_axis = data[yaxis_name]["data"].copy() + yaxis_offset
    x_axis = data[xaxis_name]["data"].copy()

    if conversion is not None:
        assert (
            "convert" in conversion and "units" in conversion
        ), "Need a dict with `convert` and `units` keys"
        data_2d = conversion["convert"](data_2d)
        data_units = conversion["units"]
    else:
        data_units = data_index[name]["units"]
    def nanlog10(x):
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.log10(x)
    data_2d = nanlog10(data_2d) if log else data_2d
    # if z (3rd coord) has been popped or it is 2d cartesian
    transpose_data = (axis_ind_map[list(axis_ind_map.keys())[-1]] != 2) or (data_nd.squeeze().ndim == 2)
    if transpose_data:
        data_2d = data_2d.T
    if only_target:
        data_2d *= other["targ"]["data"]

    assert target_loc in ["top", "bottom"]
    if target_loc == "bottom":
        data_2d = data_2d[::-1]

    # reflect data across r = 0 axis since data is axisymmetric
    if reflect_across_vertical is None:
        reflect_across_vertical = True if xaxis_name == "r" else False
    if reflect_across_vertical:
        x_axis = np.append(-x_axis[::-1], x_axis)
        # mainly for magnetic fields
        reflected_data_sign = -1 if data_index[name]["divergent"] else 1
        data_2d = np.append(reflected_data_sign * np.fliplr(data_2d), data_2d, axis=1)

    # zoom in to part of the data
    if xaxis_range is None:
        xaxis_range = [np.min(x_axis), np.max(x_axis)]
    if yaxis_range is None:
        yaxis_range = [np.min(y_axis), np.max(y_axis)]
    x_mask = (x_axis >= xaxis_range[0]) & (x_axis <= xaxis_range[1])
    y_mask = (y_axis >= yaxis_range[0]) & (y_axis <= yaxis_range[1])

    x_axis = x_axis[x_mask]
    y_axis = y_axis[y_mask]
    data_2d = data_2d[np.ix_(y_mask, x_mask)]

    extent = [*xaxis_range, *yaxis_range]

    if data_plot_lims is None:
        data_plot_lims = [np.min(data_2d), np.max(data_2d)]
    
    cmap = kwargs.pop("cmap", data_index[name]["cmap"])

    data_2d = np.nan_to_num(data_2d, nan=0.0)

    p = ax.imshow(
        data_2d,
        extent=extent,
        origin="lower",
        cmap=cmap,
        vmin=data_plot_lims[0],
        vmax=data_plot_lims[1],
        **kwargs,
    )
    if title:
        ax.set_title(f"$t = {np.round(data[name]['time_ns'], 3)}$ ns")
    ax.grid(False)
    if object_text:
        ax.text(
            extent[0] + 0.01,
            extent[2] + 0.01,
            f"object {obj}" if isinstance(obj, int) else "",
            ha="left",
            va="bottom",
            color="tab:blue",
            fontsize=8,
        )
    if cbar:
        cbar = plt.gcf().colorbar(p, ax=ax)
        label = (
            f"log({data_index[name]['label']})" if log else data_index[name]["label"]
        )
        cbar.set_label(f"{label} [{data_units}]", fontsize=15)
    if axislabels:
        ax.set_xlabel(f"{xaxis_name} [{data_index[xaxis_name]['units']}]", fontsize=15)
        ax.set_ylabel(f"{yaxis_name} [{data_index[yaxis_name]['units']}]", fontsize=15)

    if return_data:
        return p, {"x": x_axis, "y": y_axis, "data": data_2d}
    else:
        return p
    

def animate_2d(
    name,
    data,
    ax,
    xaxis_range=None,
    yaxis_range=None,
    yaxis_offset=0,
    conversion=None,
    target_loc="bottom",
    cbar=True,
    title=False,
    axislabels=False,
    reflect_across_vertical=False,
    **kwargs,
):
    # colorbar
    obj = data[0][name]["object_id"]
    fig = plt.gcf()
    print(kwargs)
    if cbar:
        # log = kwargs.get("log", data_index[name]["log"])
        # data_plot_lims = kwargs.get(
        #     "data_plot_lims",
        #     data_index[name].get("data_plot_lims", None),
        # )
        ds = load_time_series(obj)[0]
        dummy_data = compute([name, "z"], obj, ds=ds)
        p = plot_2d(
            name,
            dummy_data,
            ax,
            cbar=True
            **kwargs
            # data_plot_lims=data_plot_lims, 
            # log=log
        )
        # cbar = plt.gcf().colorbar(p, ax=ax)
        # label = (
        #     f"log({data_index[name]['label']})" if log else data_index[name]["label"]
        # )
        # units = data_index[name]["units"]
        # cbar.set_label(f"{label} [{units}]", fontsize=15)
    print(kwargs)
    def animate(i):
        ax.clear()
        plot_2d(
            name,
            data[i],
            ax,
            xaxis_range=xaxis_range,
            yaxis_range=yaxis_range,
            yaxis_offset=yaxis_offset,
            conversion=conversion,
            return_data=False,
            target_loc=target_loc,
            cbar=False,
            title=title,
            axislabels=axislabels,
            reflect_across_vertical=reflect_across_vertical,
            **kwargs,
        )

    ani = FuncAnimation(fig, animate, frames=len(data), interval=50)
    ani.save(f"obj_{obj}_{name}test.mp4", writer="ffmpeg", dpi=300, bitrate=5000)

    

def place_object_text(ax, obj, text=""):
    xmin = ax.get_xlim()[0]
    ymin = ax.get_ylim()[0]
    obj_text = f"object {obj}" if isinstance(obj, int) else ""
    ax.text(
        xmin + (0.01 * xmin),
        ymin + (0.01 * ymin),
        obj_text + text,
        ha="left",
        va="bottom",
        color="tab:blue",
        fontsize=8,
    )


def plot_amr_grid(ds, ax, refinement_filter, widths=None, target_loc="bottom"):
    """Plot amr grid from flash.

    ds: yt.frontends.flash.data_structures.FLASHDataset
        yt dataset
    ax: matplotlib.axes.Axes
        ax to plot on
    refinement_filter: func
        e.g. `lambda level: level != 4` would only show refinement level 4.
        the levels start at zero.
    target_loc: str
        location of target. Default "bottom" flips the grid.
        put anything else have it normal.
    """

    ymin = ds.domain_left_edge[1]
    ymax = ds.domain_right_edge[1]

    # TODO: make default widths
    # TODO: add option for plotting nbx, nby

    for grid in ds.index.grids[:]:
        if refinement_filter(grid.Level):
            continue

        left_edge = grid.LeftEdge
        right_edge = grid.RightEdge
        level = grid.Level

        x0 = left_edge[0]
        x1 = right_edge[0]

        y0_orig = left_edge[1]
        y1_orig = right_edge[1]

        # Flip second coordinate (z or y) of the grid
        if target_loc == "bottom":
            y0 = ymax - (y1_orig - ymin)
            y1 = ymax - (y0_orig - ymin)
        else:
            y0 = y0_orig
            y1 = y1_orig

        rect = patches.Rectangle(
            (x0, y0),
            x1 - x0,
            y1 - y0,
            linewidth=widths[level],
            edgecolor=f"C{level % 10}",
            facecolor="none",
            alpha=0.8,
        )
        ax.add_patch(rect)


def plot_laser_profile(object_id, ax=None, return_data=False, beam_labels=None, colors=None, obj_text=True, show_legend=True, **kwargs):
    if ax is None:
        __, ax = plt.subplots(figsize=(8, 6))
    if isinstance(object_id, int) or isinstance(object_id, str):
        variables = parse_params_file(object_id)
    elif isinstance(object_id, dict):
        variables = object_id
    n_pulses = variables["ed_numberOfPulses"]
    
    data = load_laser_profile(object_id)
    times = data["times"]
    powers = data["powers"]
    pulse_to_beams_map = data["pulse_to_beams_map"]

    for pulse in range(n_pulses):
        beam_label = pulse_to_beams_map[pulse+1] if not beam_labels else beam_labels[pulse]
        label = kwargs.get("label", f"pulse {pulse+1}: {beam_label}")
        color = kwargs.get("color", f"C{pulse % 10}" if not colors else colors[pulse])
        ax.plot(
            times[pulse],
            powers[pulse],
            label=label,
            color=color,
            **kwargs,
        )
    ax.set_xlabel("time [ns]", fontsize=12)
    ax.set_ylabel("power [W]", fontsize=12)
    if show_legend:
        ax.legend()
    if obj_text:
        ax.text(
            0.01,
            0.01,
            f"object {object_id}" if isinstance(object_id, int) else obj_text,
            ha="left",
            va="bottom",
            color="tab:blue",
            fontsize=8,
        )
    plt.tight_layout()
    if return_data:
        return {"times": times, "powers": powers, "pulse_to_beams_map": pulse_to_beams_map}
