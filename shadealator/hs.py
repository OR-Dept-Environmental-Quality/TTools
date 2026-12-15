"""Setup and run Heat Source solar models using the TTools nodes feature class"""

import csv
import subprocess
import sys
from inspect import signature
from pathlib import Path
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

from shadealator.utils import read_to_list, write_input

from ttools.geo_package import read_fc
from ttools.utils import message

# Name of Heat Source excel sheets
# copied from heat source v 9.1.0 at commit 763f4e0
sheetnames = {
    "controlfile": "Control Settings",
    "bcfile": "Boundary Conditions",
    "accretionfile": "Accretion Flow",
    "morphfile": "Morphology Data",
    "lcdatafile": "Land Cover Data",
    "lccodefile": "Land Cover Codes",
    "metsitesfile": "Meteorological Sites",
    "tribsitesfile": "Tributary Sites",
    "metfiles": "Meteorological Data",
    "tribfiles": "Tributary Data",
}

def make_lccodes(nodes_fc, lccodefile, canopy_data, height=None, canopy=None, lai=None, k=None,
                 overhang=None, canopydepth=None, overwrite_data=False):
    """Make the Heat Source land cover codes input file

    Creates a CSV or XLSX land cover codes input file by reading nodes_fc
    and the land cover values sampled by TTools step 5. Codes are derived by reading from the
    attribute fields beginning with "LC_". The output includes a unique set of those codes across all nodes.
    The no data value of -9999 is also included if present.

    Land cover attributes (Height, Canopy Cover, etc) for each code can be included in the output if they are
    supplied to the function. Constant numeric values, Python lambda functions, or other named
    functions can be used to calculate the attribute. Functions are passed as written in Python. They are not strings or
    wrapped in quotes.

    Examples:

    `canopy=0.85` assigns 0.85 as the canopy cover value to every code.

    `canopy=lambda height: 0.85 if height > 0 else 0` assigns 0.85 as the canopy cover if height is greater than 0,
    otherwise 0 is assigned.

    `height=lambda code: float(code[-3:])` uses the last three characters of each code as the height, assuming those
    characters represent a height. If the code is 12103, the returned value for height would be 103.

    `height=lambda code: round(float(code), 1) if float(code) > 0 else 0` rounds the land cover codes to the tenths place
    if the code is greater than zero, otherwise the height is set to zero. This assumes the land cover codes are
    numeric values.

    `canopydepth=lambda height: height * 0.75` would set canopy depth as 75% of the height for that code.

    For a named function, say canopy_lookup(...)

    def canopy_lookup(code):
        if code == 3011:
            return 0.00
        else:
            return 0.85

    Then use the function like below. Note parentheses and the code argument are not included.
    make_lccodes(nodes_fc, lccodefile, canopy_data, canopy=canopy_lookup)

   The land cover attributes are blank in the output if the functon arguments are excluded or left
   at the default of None.

    Parameters:
        nodes_fc (str): Path to the TTools node feature class with at least steps 1 and 5 completed.
        lccodefile (str): Path and name of the output land cover codes file. The lccodefile can be used
            for input into setup_solar(...), or a Heat Source model.
            The output format is either a CSV or Microsoft Excel file. Use either .csv or .xlsx extension
            with the output file name. If the extension is omitted .xlsx is used.
        canopy_data (str): Controls the canopy metric used in land cover attribtue inputs. Use ‘LAI’ for
            effective leaf area index based inputs, or ‘CanopyCover’ for canopy cover based inputs.
        height (float or callable, optional): The height above local ground elevation (meters).
            Values passed or calculated are written to the HEIGHT column of lccodefile.  Can be set as a constant
            numeric value, a Python lambda function, or other named function. The function accepts `code` to access
            values in the CODE column. No values are written if None. Default is None.
        canopy (float or callable, optional): Canopy cover as a decimal fraction (0-1). Values passed or calculated
            are written to the CANOPY column of the output. Used when canopy_data = "CanopyCover".
            Can be set as a constant numeric value, a Python lambda function, or other named function.
            The function accepts `code` or 'height' to access values in the CODE or HEIGHT columns.
            No values are written if None. Default is None.
        lai (float or callable, optional): Effective Leaf Area Index (dimensionless). Values passed or calculated
            are written to the LAI column of the output. Used when canopy_data = "LAI". Can be set as a constant
            numeric value, a Python lambda function, or other named function. The function accepts `code`,
            or 'height' to access values in the CODE or HEIGHT columns.
            No values are written if None. Default is None.
        k (float or callable, optional): k extinction coefficient (dimensionless). Values passed or calculated are
            written to the k column of the output. Used when canopy_data = "LAI". Can be set as a constant numeric
            value,a Python lambda function, or other named function. The function accepts `code`, 'height', or 'lai'
            to access values in the CODE, HEIGHT, or LAI columns.
            No values are written if None. Default is None.
        overhang (float or callable, optional): The horizontal distance (meters) that vegetation overhangs
            over a stream. Values passed or calculated are written to the OVERHANG column of the output. Can be set as a
            constant numeric value, a Python lambda function, or other named function. The function accepts
            `code` and 'height' to access values in the  CODE and HEIGHT columns. When canopy_data = "CanopyCover",
            the function accepts 'canopy' to access values in the CANOPY column. When canopy_data = "LAI" 'lai'
            and 'k' can be used to access values in the LAI and k columns.
            No values are written if None. Default is None.
        canopydepth (float or callable, optional): Vertical distance through the vegetation foliage from the canopy
            top to the canopy base (meters). Used for calculation of the Beer's law extinction coefficient.
            Values passed or calculated are written to the CANOPY_DEPTH column of the output. Can be set as a
            constant numeric value, a Python lambda function, or other named function. The function accepts
            `code`, 'height', and 'overhang' to access values in the  CODE, HEIGHT, and OVERHANG columns.
            When canopy_data = "CanopyCover", the function accepts 'canopy' to access values in the CANOPY column.
            When canopy_data = "LAI" 'lai' and 'k' can be used to access values in the LAI and k columns.
            No values are written if None. Default is None.
        overwrite_data (bool): True/False flag indicating if an existing lccodefile can be overwritten.
            Default is False.

    Outputs:
        lccodefile in CSV or XLSX format.

    Returns:
        int: 0 after writing lccodefile or skipping an existing file when overwrite_data = False.

    """

    lccodefile = Path(lccodefile).expanduser().resolve()

    ext = lccodefile.suffix.lower()
    sheetname = sheetnames["lccodefile"]

    if not ext:
        ext = ".xlsx"
        sheetname = sheetnames["lccodefile"]
        lccodefile = lccodefile.with_suffix(ext)

    if ext not in [".xlsx", ".csv"]:
        raise ValueError(f"{lccodefile.name} must be an Excel '.xlsx' or '.csv' file.")
    csv_mode = ext == ".csv"

    if lccodefile.exists() and not overwrite_data:
        return 0

    nodeDict = read_fc(nodes_fc)
    lc_keys = [key for key in next(iter(nodeDict.values())) if key.startswith("LC_")]

    # list of unique lc codes
    codes = sorted({code[field] for code in nodeDict.values() for field in lc_keys}, key=str)

    fields = [["height", height]]
    if canopy_data == "CanopyCover":
        headers = ["NAME", "CODE", "HEIGHT", "CANOPY", "OVERHANG", "CANOPY_DEPTH"]
        fields += [["canopy", canopy]]
    elif canopy_data == "LAI":
        headers = ["NAME", "CODE", "HEIGHT", "LAI", 'k', "OVERHANG", "CANOPY_DEPTH"]
        fields += [["lai", lai], ["k", k]]
    else:
        raise ValueError("Canopy data must be either CanopyCover or LAI")

    fields += [["overhang", overhang], ["canopydepth", canopydepth]]

    # Convert the text input to a float or a callable lambda
    for i, (name, value) in enumerate(fields):
        if isinstance(value, str):
            value = value.strip()
            fields[i] = (name, eval(value, {}) if value.startswith("lambda") else float(value))

    callable_args = {name: signature(value).parameters for name, value in fields if callable(value)}

    lccodes = []
    for code in codes:
        values = {"code": code}
        for name, value in fields:
            if name in callable_args:
                args = {p: values[p] for p in callable_args[name]}
                value = value(**args)
            values[name] = float(value) if value is not None else None
        lccodes.append(["", code] + [values[name] for name, _ in fields])

    write_input(path=lccodefile, headers=headers, rows=lccodes, sheetname=sheetname, csv_mode=csv_mode)
    return 0

def setup_solar(nodes_fc, model_grouping_field, longsample, trans_count, transsample_count, transsample_distance,
                lccodefile, canopy_data, heatsource8, lcsampmethod, emergent, modelstart, modelend,
                offset, dt, outputdt, model_dir, inputdir="inputs", outputdir="outputs", csv_mode=False,
                overwrite=False, usertxt=None, name=None):

    """Create Heat Source solar model from TTools nodes"""

    hs_exe = Path(Path(__file__).resolve().parent, "bin", "hs.exe")
    model_dir = Path(model_dir).expanduser().resolve()
    ext = ".csv" if csv_mode else ".xlsx"
    model_run_list = Path(model_dir, "Model_Run_List" + ext)
    lccodefile_cf = Path(lccodefile).stem + ext

    nodeDict = read_fc(nodes_fc)

    # model groups is a dict keyed by the model group value which holds a dict of the nodes
    model_groups = {}

    for nodeID, data in nodeDict.items():
        model_group_val = data[model_grouping_field]
        model_groups.setdefault(model_group_val, {})[nodeID] = data

    # TODO Some error checking for names that can't be used as folder names
    # The folder names are the same as each model group val
    folders = sorted(model_groups, key=str)

    control_file = "HeatSource_Control" + ext
    lccodes_data = read_to_list(Path(lccodefile).expanduser().resolve())
    control_files = []
    model_rows = []

    for model_group_val in folders:
        msg = "Setting up solar model for {0}".format(model_group_val)
        message(msg)

        group_nodes = model_groups[model_group_val]
        node_count = len(group_nodes)
        node_ids = sorted(group_nodes, reverse=True)

        run_dir = Path(model_dir, str(model_group_val))
        run_inputdir = Path(run_dir, inputdir).resolve()
        run_outputdir = Path(run_dir, outputdir).resolve()
        run_dir.mkdir(parents=True, exist_ok=True)
        run_inputdir.mkdir(parents=True, exist_ok=True)
        run_outputdir.mkdir(parents=True, exist_ok=True)

        # This makes a unique list of every file in the run and input dir so an existing file won't
        # get overwritten if overwrite = False
        existing_files = set(run_dir.iterdir()) | set(run_inputdir.iterdir())
        length = (node_count - 1) * longsample / 1000

        # setup the control file
        control_path = Path(run_dir, control_file)
        control_cmd = [
            str(hs_exe), "setup", "-cf", "-md", str(run_dir),
            "-set", "inputdir={0}".format(run_inputdir),
            "-set", "outputdir={0}".format(run_outputdir),
            "-set", "length={0}".format(length),
            "-set", "longsample={0}".format(longsample),
            "-set", "dx={0}".format(longsample),
            "-set", "outputkm=all",
            "-set", "datastart={0}".format(modelstart),
            "-set", "modelstart={0}".format(modelstart),
            "-set", "modelend={0}".format(modelend),
            "-set", "dataend={0}".format(modelend),
            "-set", "flushdays=0",
            "-set", "offset={0}".format(offset),
            "-set", "dt={0}".format(dt),
            "-set", "outputdt={0}".format(outputdt),
            "-set", "metsites=1",
            "-set", "tribsites=0",
            "-set", "morphfile=morphology{0}".format(ext),
            "-set", "lcdatafile=landcover{0}".format(ext),
            "-set", "lccodefile={0}".format(lccodefile_cf),
            "-set", "trans_count={0}".format(trans_count),
            "-set", "transsample_count={0}".format(transsample_count),
            "-set", "transsample_distance={0}".format(transsample_distance),
            "-set", "emergent={0}".format(emergent),
            "-set", "canopy_data={0}".format(canopy_data),
            "-set", "lcsampmethod={0}".format(lcsampmethod),
            "-set", "heatsource8={0}".format(heatsource8),
            "-set", "usertxt={0}".format("" if usertxt is None else usertxt),
            "-set", "name={0}".format("" if name is None else name),
        ]

        if csv_mode:
            control_cmd.append("-csv")

        # Setup the model input files
        input_cmd = [str(hs_exe), "setup", "-mi", "-md", str(run_dir)]

        for cmd in (control_cmd, input_cmd):
            if overwrite:
                cmd.append("-o")
            try:
                result = subprocess.run(cmd, check=True, stderr=subprocess.PIPE, text=True)
            except subprocess.CalledProcessError as exc:
                msg = "Heat Source setup failed for model {0!r}.\nModel directory: {1}\n{2}".format(
                    model_group_val, run_dir, exc.stderr)
                raise RuntimeError(msg) from exc
            sys.stderr.write(result.stderr)

        lookup_rows = []

        input_files = (("morphfile", "morphology" + ext), ("lcdatafile", "landcover" + ext))

        for file_key, filename in input_files:
            path = Path(run_inputdir, filename)
            data = read_to_list(path=path, sheetname=sheetnames[file_key])
            headers = data[0]
            rows = data[1:]

            if path in existing_files and not overwrite:
                if file_key == "morphfile":
                    for row in rows:
                        streamID = group_nodes[int(row[1])]["STREAM_ID"]
                        lookup_rows.append([model_group_val, streamID, row[1], row[2], str(run_outputdir)])
                continue


            if file_key == "lcdatafile" and not heatsource8:
                topo_fields = ("TOPO_NE", "TOPO_E", "TOPO_SE", "TOPO_S", "TOPO_SW", "TOPO_W", "TOPO_NW", "TOPO_N")
                node_fields = group_nodes[node_ids[0]]

                # This looks for either topo3 or topo8 fields
                if not all(field in node_fields for field in topo_fields):
                    headers = headers[:5] + ["TOPO_W", "TOPO_S", "TOPO_E"] + headers[13:]
                    rows = [row[:5] + [None, None, None] + row[13:] for row in rows]

            fields = headers[3:]
            if file_key == "lcdatafile" and heatsource8:
                for i, field in enumerate(fields):
                    if field.startswith(("LC_", "ELE_")) and field != "LC_T0_S0":
                        prefix, tran, sample = field.split("_")
                        tran = ("NE", "E", "SE", "S", "SW", "W", "NW").index(tran) + 1
                        fields[i] = "{0}_T{1}_{2}".format(prefix, tran, sample)

            for row, nodeID in zip(rows, node_ids):
                row[0], row[1] = model_group_val, nodeID
                for i, field in enumerate(fields, start=3):
                    if file_key == "lcdatafile" or field == "ELEVATION":
                        row[i] = group_nodes[nodeID][field]
                if file_key == "morphfile":
                    streamID = group_nodes[nodeID]["STREAM_ID"]
                    lookup_rows.append([model_group_val, streamID, nodeID, row[2], str(run_outputdir)])

            write_input(path=path, headers=headers, rows=rows, sheetname=sheetnames[file_key], csv_mode=csv_mode)

        path = Path(run_dir, "HeatSource_Met_Sites" + ext)
        if overwrite or path not in existing_files:
            data = read_to_list(path, sheetname=sheetnames["metsitesfile"])
            data[1][2] = lookup_rows[0][3]

            write_input(path=path, headers=data[0], rows=data[1:],
                        sheetname=sheetnames["metsitesfile"], csv_mode=csv_mode)

        path = Path(run_inputdir, "metsite1" + ext)
        if overwrite or path not in existing_files:
            data = read_to_list(path=path, sheetname=sheetnames["metfiles"])

            for row in data[1:]:
                row[1] = 0

            write_input(path=path, headers=data[0], rows=data[1:],
                        sheetname=sheetnames["metfiles"], csv_mode=csv_mode)

        path = Path(run_inputdir, lccodefile_cf)
        if overwrite or path not in existing_files:
            write_input(path=path, headers=lccodes_data[0], rows=lccodes_data[1:],
                        sheetname=sheetnames["lccodefile"], csv_mode=csv_mode)

        path = Path(run_outputdir, "node_lookup.csv")
        if overwrite or not path.exists():
            with path.open("w", newline="", encoding="utf-8") as output:
                writer = csv.writer(output)
                writer.writerow(["MODEL", "STREAM_ID", "NODE_ID", "STREAM_KM", "OUTPUTDIR"])
                writer.writerows(lookup_rows)

        control_files.append(str(control_path))
        model_rows.append([model_group_val, str(run_dir), ""])

    if overwrite or not model_run_list.exists():
        write_input(path=model_run_list, headers=["MODEL", "MODEL_DIR", "STATUS"], rows=model_rows,
                    sheetname="Model Run List", csv_mode=csv_mode)

    return control_files


def run_solar(model_run_list, overwrite=False, concurrent_models=1):
    """Run Heat Source solar models"""

    hs_exe = Path(Path(__file__).resolve().parent, "bin", "hs.exe")
    model_list_path = Path(model_run_list).expanduser().resolve()
    csv_mode = model_list_path.suffix.lower() == ".csv"
    model_list = read_to_list(model_list_path, sheetname="Model Run List")
    model_list_headers = model_list[0]
    model_list_rows = model_list[1:]

    run_models = iter(model_row for model_row in model_list_rows if overwrite or model_row[2] != "complete")
    error = None
    with ThreadPoolExecutor(max_workers=concurrent_models) as executor:
        pending = {}
        while True:
            if error is None:
                for _ in range(concurrent_models - len(pending)):
                    model_row = next(run_models, None)
                    if model_row is None:
                        break
                    model_group_val, model_dir, status = model_row
                    msg = "Running solar model for {0}".format(model_group_val)
                    message(msg)
                    model_row[2] = "running"
                    write_input(path=model_list_path, headers=model_list_headers,
                                rows=model_list_rows, sheetname="Model Run List", csv_mode=csv_mode)
                    cmd = [str(hs_exe), "run", "-s", "-md", model_dir]
                    future = executor.submit(subprocess.run, cmd, check=True,
                                             stdout=subprocess.PIPE,
                                             stderr=subprocess.PIPE, text=True)
                    pending[future] = model_row
            if not pending:
                break

            complete, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in complete:
                model_row = pending.pop(future)
                try:
                    result = future.result()
                except Exception as exc:
                    model_row[2] = "failed"
                    if error is None:
                        error = exc
                        error_model = model_row
                else:
                    model_row[2] = "complete"
                    msg = result.stdout
                    message(msg)
                    sys.stderr.write(result.stderr)
            write_input(path=model_list_path, headers=model_list_headers,
                        rows=model_list_rows, sheetname="Model Run List", csv_mode=csv_mode)

    if error is not None:
        if isinstance(error, subprocess.CalledProcessError):
            msg = "Heat Source {0!r} failed.\nModel directory: {1}\n{2}".format(error_model[0],
                                                                                error_model[1],
                                                                                error.stderr)
            raise RuntimeError(msg) from error
        raise error
