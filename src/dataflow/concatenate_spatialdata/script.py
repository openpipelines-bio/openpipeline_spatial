import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import spatialdata as sd
from pandas.api.types import is_string_dtype

## VIASH START
par = {
    "inputs": ["input1.zarr", "input2.zarr"],
    "input_table": None,
    "sample_names": None,
    "output": "output.zarr",
    "output_table": "table",
    "output_region_key": "region",
    "output_instance_key": "instance_key",
    "add_sample_tables": True,
    "attrs_merge": None,
    "anndata_join": "inner",
    "anndata_merge": None,
    "anndata_uns_merge": None,
    "anndata_label": None,
    "anndata_pairwise": False,
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from setup_logger import setup_logger  # noqa: E402

ORIGINAL_ID_COLUMN = "original_instance_id"


def get_unique_names_from_inputs(inputs):
    """Derive unique dataset names from input file stems.

    Duplicate stems are disambiguated with numeric suffixes (_2, _3, …).
    """
    names = []
    names_seen = set()
    for input_path in inputs:
        name = Path(input_path).stem
        if name in names_seen:
            count = 2
            candidate = f"{name}_{count}"
            while candidate in names_seen:
                count += 1
                candidate = f"{name}_{count}"
            name = candidate
        names.append(name)
        names_seen.add(name)
    return names


def check_sample_names(names):
    """Raise an error if SpatialData does not accept the names in element names."""
    invalid = [
        name for name in names if not all(c.isalnum() or c in "_-." for c in name)
    ]
    if invalid:
        raise ValueError(
            "Sample names have characters that are not valid in element names: "
            f"{invalid}. Use --sample_names to set names with only letters, numbers, "
            "underscores, dots and hyphens."
        )
    if len({name.lower() for name in names}) < len(names):
        raise ValueError(
            f"Sample names must not differ only in case, got {names}. Use "
            "--sample_names to set other names."
        )


def check_table(sdata, table_name, input_path):
    """Raise an error if a table is not in a SpatialData object."""
    if table_name not in sdata.tables:
        raise ValueError(
            f"Table '{table_name}' not found in '{input_path}'. "
            f"Available tables: {list(sdata.tables.keys())}"
        )


def check_output_table(output_names, table_name):
    """Raise an error if the output table would replace another element."""
    if table_name in output_names:
        raise ValueError(
            f"The output already has an element '{table_name}'. Use --output_table to "
            "set another name for the concatenated table."
        )


def check_annotated_tables(sdata, input_path, removed_table):
    """Raise an error if a table does not annotate an element.

    SpatialData objects can have these tables but sd.concatenate does not accept them.
    The removed table is not checked because it is not given to sd.concatenate.
    """
    for table_name, table in sdata.tables.items():
        if table_name != removed_table and table.uns.get("spatialdata_attrs") is None:
            raise ValueError(
                f"Table '{table_name}' in '{input_path}' does not annotate an "
                "element (no 'spatialdata_attrs' in uns), so it cannot be "
                "concatenated. Use spatialdata.models.TableModel.parse to annotate "
                "an element, or remove the table. If no main table annotates an "
                "element, you can also use --add_sample_tables false."
            )


def check_regions(sdata, table, input_path):
    """Raise an error if a main table annotates elements that are not in the input."""
    missing = [
        region
        for region in get_regions(table)
        if not any(region in e for e in (sdata.shapes, sdata.labels, sdata.points))
    ]
    if missing:
        raise ValueError(
            f"The main table annotates elements that are not in '{input_path}': "
            f"{missing}."
        )


def get_regions(table):
    """Get the names of the elements that a table annotates as a list."""
    regions = table.uns["spatialdata_attrs"].get("region", [])
    if isinstance(regions, str):
        return [regions]
    return list(regions)


def has_string_ids(table):
    """Check if the instance IDs of a table are strings."""
    instance_key = table.uns["spatialdata_attrs"]["instance_key"]
    return is_string_dtype(table.obs[instance_key])


def add_original_ids(df, ids):
    """Add the original IDs, unless an earlier concatenation already added them."""
    if ORIGINAL_ID_COLUMN not in df.columns:
        df[ORIGINAL_ID_COLUMN] = ids


def get_linked_elements(sdata, regions):
    """Get the elements and tables that must have the same type of IDs.

    Other tables can annotate the same elements as the main table, and those
    tables can also annotate other elements.
    """
    regions = set(regions)
    while True:
        tables = [
            table
            for table in sdata.tables.values()
            if table.uns.get("spatialdata_attrs") is not None
            and regions & set(get_regions(table))
        ]
        linked_regions = regions.union(*(get_regions(table) for table in tables))
        if linked_regions == regions:
            return sorted(regions), tables
        regions = linked_regions


def convert_ids_to_strings(sdata, regions):
    """Convert the integer IDs of shapes and the tables that annotate them."""
    regions, tables = get_linked_elements(sdata, regions)
    for region in regions:
        # Tables can annotate elements that are not in the object
        if region not in sdata.shapes:
            continue
        shapes = sdata.shapes[region].copy()
        shapes.index = shapes.index.astype(str)
        sdata.shapes[region] = shapes
    for table in tables:
        instance_key = table.uns["spatialdata_attrs"]["instance_key"]
        table.obs[instance_key] = table.obs[instance_key].astype(str)


def check_integer_conversion(sdata, regions, new_key, sample_name):
    """Raise an error if string IDs cannot be converted to integers."""
    regions, tables = get_linked_elements(sdata, regions)
    for table in tables:
        instance_key = table.uns["spatialdata_attrs"]["instance_key"]
        check_new_obs_key(
            table, instance_key, new_key, sample_name, "--output_instance_key"
        )
    for region in regions:
        if region in sdata.points:
            raise ValueError(
                f"Cannot combine the string IDs of points '{region}' in sample "
                f"'{sample_name}' with the integer IDs of other samples. Only the "
                "IDs of shapes can be converted."
            )
        if region in sdata.shapes and not sdata.shapes[region].index.is_unique:
            raise ValueError(
                f"Cannot convert the string IDs of '{region}' in sample "
                f"'{sample_name}' to integers because it has duplicate IDs."
            )


def convert_ids_to_integers(sdata, regions, new_key):
    """Convert the string IDs of shapes and the tables that annotate them.

    The integer IDs are the positions of the instances in the shapes. They are
    stored in a new obs column, and the string IDs are stored in both the shapes
    and the tables. Use check_integer_conversion first.
    """
    regions, tables = get_linked_elements(sdata, regions)

    string_ids = []
    for table in tables:
        instance_key = table.uns["spatialdata_attrs"]["instance_key"]
        string_ids.append(table.obs[instance_key].astype(str))
        add_original_ids(table.obs, string_ids[-1])
        table.obs[new_key] = -1
        table.uns["spatialdata_attrs"]["instance_key"] = new_key

    for region in regions:
        all_ids = pd.Index([], dtype=str)
        # Tables can annotate elements that are not in the object
        if region in sdata.shapes:
            shapes = sdata.shapes[region].copy()
            all_ids = shapes.index.astype(str)
            add_original_ids(shapes, all_ids)
            shapes.index = pd.Index(range(len(shapes)), dtype="int64")
            sdata.shapes[region] = shapes

        # Instances that are not in the shapes get integers after those that are
        table_rows = [
            (table.obs[table.uns["spatialdata_attrs"]["region_key"]] == region)
            for table in tables
        ]
        for ids, rows in zip(string_ids, table_rows):
            all_ids = all_ids.append(pd.Index(ids[rows], dtype=all_ids.dtype))
        all_ids = all_ids.unique()
        for table, ids, rows in zip(tables, string_ids, table_rows):
            table.obs.loc[rows, new_key] = all_ids.get_indexer(ids[rows])


def check_new_obs_key(table, old_key, new_key, sample_name, argument):
    """Raise an error if a new key would replace another obs column."""
    if new_key != old_key and new_key in table.obs.columns:
        raise ValueError(
            f"Cannot use '{new_key}' instead of '{old_key}' because the table of "
            f"sample '{sample_name}' already has a column '{new_key}'. Set another "
            f"name with {argument}."
        )


def get_output_key(tables, key_type, default, logger):
    """Get the key that all tables have, or the default if the keys differ."""
    keys = {table.uns["spatialdata_attrs"][key_type] for table in tables}
    if len(keys) == 1:
        return keys.pop()
    if keys:
        logger.info(
            "Input tables have different values for %s %s – using '%s'.",
            key_type,
            sorted(keys),
            default,
        )
    return default


def main(par):
    logger = setup_logger()
    logger.info("Concatenate SpatialData (spatialdata v%s)", sd.__version__)

    for argument in ["output_region_key", "output_instance_key", "anndata_label"]:
        if par[argument] == ORIGINAL_ID_COLUMN:
            raise ValueError(
                f"--{argument} cannot be '{ORIGINAL_ID_COLUMN}', because this column "
                "is used for the original instance IDs."
            )

    if not par["input_table"]:
        par["input_table"] = ["table"] * len(par["inputs"])
    elif len(par["input_table"]) != len(par["inputs"]):
        raise ValueError(
            f"Got {len(par['input_table'])} values for --input_table and "
            f"{len(par['inputs'])} values for --inputs. Give one table name "
            "for each input, or do not set --input_table."
        )

    if not par["sample_names"]:
        par["sample_names"] = get_unique_names_from_inputs(par["inputs"])
    elif len(par["sample_names"]) != len(par["inputs"]):
        raise ValueError(
            f"Got {len(par['sample_names'])} values for --sample_names and "
            f"{len(par['inputs'])} values for --inputs. Give one sample name "
            "for each input, or do not set --sample_names."
        )
    elif len(set(par["sample_names"])) != len(par["sample_names"]):
        raise ValueError(
            f"Values for --sample_names must be unique, got {par['sample_names']}."
        )

    if len(par["inputs"]) == 1:
        logger.warning(
            "Only one input provided – writing to output without concatenation."
        )
        logger.info("Reading single input '%s'", par["inputs"][0])
        name = par["sample_names"][0]
        sdata = sd.read_zarr(par["inputs"][0])
        check_table(sdata, par["input_table"][0], par["inputs"][0])
        if par["output_table"] != par["input_table"][0]:
            check_output_table(sdata, par["output_table"])

        logger.info("Applying table merge settings via anndata.concat…")
        original_attrs = sdata[par["input_table"][0]].uns.get("spatialdata_attrs")
        sdata[par["output_table"]] = ad.concat(
            {name: sdata[par["input_table"][0]]},
            join=par["anndata_join"],
            merge=par["anndata_merge"],
            uns_merge=par["anndata_uns_merge"],
            label=par["anndata_label"],
            index_unique="-",
            pairwise=par["anndata_pairwise"],
        )
        if original_attrs is not None:
            sdata[par["output_table"]].uns["spatialdata_attrs"] = original_attrs

        if (
            not par["add_sample_tables"]
            and par["input_table"][0] != par["output_table"]
        ):
            logger.info("Removing sample table '%s'", par["input_table"][0])
            del sdata[par["input_table"][0]]

        logger.info("Writing SpatialData to '%s'", par["output"])
        sdata.write(par["output"])
        logger.info("Done.")
        return 0

    check_sample_names(par["sample_names"])

    logger.info("Reading %d SpatialData objects…", len(par["inputs"]))
    sdatas = {}
    main_tables = {}
    for name, input_path, input_table in zip(
        par["sample_names"], par["inputs"], par["input_table"]
    ):
        logger.info("  %s  ←  %s (table '%s')", name, input_path, input_table)
        sdatas[name] = sd.read_zarr(input_path)
        check_table(sdatas[name], input_table, input_path)
        main_tables[name] = sdatas[name][input_table]

    annotated_tables = {
        name: table
        for name, table in main_tables.items()
        if table.uns.get("spatialdata_attrs") is not None
    }
    if annotated_tables and len(annotated_tables) < len(main_tables):
        unannotated = [name for name in main_tables if name not in annotated_tables]
        raise ValueError(
            "Main tables of some inputs do not annotate an element (no "
            f"'spatialdata_attrs' in uns), but others do: {unannotated}. Use "
            "spatialdata.models.TableModel.parse to annotate an element."
        )

    output_names = set()
    for name, input_path, input_table in zip(
        par["sample_names"], par["inputs"], par["input_table"]
    ):
        # sd.concatenate adds the sample names as suffixes. The main tables are
        # removed before that if the sample tables are not added.
        removed_table = None if par["add_sample_tables"] else input_table
        check_annotated_tables(sdatas[name], input_path, removed_table)
        if name in annotated_tables:
            check_regions(sdatas[name], annotated_tables[name], input_path)
        output_names.update(
            f"{element_name}-{name}"
            for _, element_name, _ in sdatas[name].gen_elements()
            if element_name != removed_table
        )
    check_output_table(output_names, par["output_table"])

    # All IDs in the concatenated table must have the same type. Strings are
    # preferred but only shapes can have them, the IDs of labels are integers.
    string_ids = {name: has_string_ids(t) for name, t in annotated_tables.items()}
    mixed_types = len(set(string_ids.values())) > 1
    to_strings = mixed_types and not any(
        region in sdatas[name].labels or region in sdatas[name].points
        for name, table in annotated_tables.items()
        if not string_ids[name]
        for region in get_linked_elements(sdatas[name], get_regions(table))[0]
    )
    to_integers = mixed_types and not to_strings

    region_key = get_output_key(
        annotated_tables.values(), "region_key", par["output_region_key"], logger
    )
    if to_integers:
        instance_key = par["output_instance_key"]
    else:
        instance_key = get_output_key(
            annotated_tables.values(),
            "instance_key",
            par["output_instance_key"],
            logger,
        )
    if region_key == instance_key:
        raise ValueError(
            "The region key and instance key of the output cannot both be "
            f"'{region_key}'. Set other names with --output_region_key and "
            "--output_instance_key."
        )
    for name, table in annotated_tables.items():
        attrs = table.uns["spatialdata_attrs"]
        check_new_obs_key(
            table, attrs["region_key"], region_key, name, "--output_region_key"
        )
        check_new_obs_key(
            table, attrs["instance_key"], instance_key, name, "--output_instance_key"
        )
        if to_integers and string_ids[name]:
            check_integer_conversion(
                sdatas[name], get_regions(table), instance_key, name
            )

    if par["anndata_join"] == "inner" and not set.intersection(
        *(set(table.var_names) for table in main_tables.values())
    ):
        logger.warning(
            "The concatenated table will have no variables (genes) because the main "
            "tables do not share any variables. Check that the variable names have "
            "the same format, or use --anndata_join outer."
        )

    original_ids = {}
    # Inputs from an earlier concatenation can already have original IDs. They are
    # then added for all samples, so that an inner join keeps the column.
    if mixed_types or any(
        ORIGINAL_ID_COLUMN in table.obs.columns for table in annotated_tables.values()
    ):
        original_ids = {
            name: table.obs[table.uns["spatialdata_attrs"]["instance_key"]].astype(str)
            for name, table in annotated_tables.items()
        }

    if mixed_types:
        logger.warning(
            "Samples have both string and integer instance IDs – converting all IDs "
            "to %s. The original IDs are stored in '%s'.",
            "strings" if to_strings else "integers",
            ORIGINAL_ID_COLUMN,
        )
        for name, table in annotated_tables.items():
            if string_ids[name] == to_strings:
                continue
            logger.info("  Converting the IDs of %s", name)
            if to_strings:
                convert_ids_to_strings(sdatas[name], get_regions(table))
            else:
                convert_ids_to_integers(sdatas[name], get_regions(table), instance_key)

    if not par["add_sample_tables"]:
        for name, input_table in zip(par["sample_names"], par["input_table"]):
            logger.info("  Removing sample table '%s' from %s", input_table, name)
            del sdatas[name][input_table]

    logger.info("Concatenating SpatialData objects…")
    concatenated = sd.concatenate(sdatas, concatenate_tables=False)

    # sd.concatenate loses the attrs if the inputs are a dictionary, so they are
    # merged as the uns of empty AnnData objects, which uses the same strategies
    concatenated.attrs = dict(
        ad.concat(
            [ad.AnnData(uns=dict(sdata.attrs)) for sdata in sdatas.values()],
            uns_merge=par["attrs_merge"],
        ).uns
    )

    logger.info("Concatenating main tables…")
    all_new_regions = []
    for name, table in annotated_tables.items():
        attrs = table.uns["spatialdata_attrs"]
        region_mapping = {region: f"{region}-{name}" for region in get_regions(table)}
        all_new_regions.extend(region_mapping.values())

        table.obs = table.obs.rename(
            columns={
                attrs["region_key"]: region_key,
                attrs["instance_key"]: instance_key,
            }
        )
        if name in original_ids:
            add_original_ids(table.obs, original_ids[name])
        table.obs[region_key] = table.obs[region_key].map(
            lambda x, m=region_mapping: m.get(x, x)
        )

    output_table = ad.concat(
        main_tables,
        join=par["anndata_join"],
        merge=par["anndata_merge"],
        uns_merge=par["anndata_uns_merge"],
        label=par["anndata_label"],
        index_unique="-",
        pairwise=par["anndata_pairwise"],
    )

    # The table is validated when it is added to the SpatialData object, so the
    # merged metadata must be replaced first
    if all_new_regions:
        output_table.uns["spatialdata_attrs"] = {
            "region": all_new_regions,
            "region_key": region_key,
            "instance_key": instance_key,
        }
    concatenated[par["output_table"]] = output_table

    logger.info("Writing concatenated SpatialData to '%s'…", par["output"])
    concatenated.write(par["output"])
    logger.info("Done.")


if __name__ == "__main__":
    sys.exit(main(par))
