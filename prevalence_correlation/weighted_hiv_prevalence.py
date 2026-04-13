#!/usr/bin/env python3
"""Compute population-weighted HIV prevalence estimates for wastewater catchments.

Spatially intersects wastewater sewershed (catchment) polygons with U.S. Census
ZIP Code Tabulation Area (ZCTA) polygons carrying AIDSVu ZIP-level HIV
prevalence rates, and produces a catchment-level weighted prevalence estimate
using area-fragmented implied populations.

Method
------
1. Load per-city AIDSVu ZIP-level prevalence (year 2023, stable rates only).
   The implied ZIP population is derived from reported cases and rate per 100k:
   ``implied_population = cases * 100000 / rate_per_100k``.
2. Load ZCTA polygon boundaries and join to AIDSVu ZIP rows.
3. Load sewershed polygons from one or more per-city source files (as
   configured in the site-mapping CSV), selecting rows by facility name.
4. Reproject all layers to EPSG:5070 (CONUS Albers equal-area) and intersect
   catchments with ZCTA polygons. For each intersection fragment, the
   population contribution is ``frac_area * implied_population``, where
   ``frac_area`` is the fraction of the parent ZCTA that falls inside the
   catchment.
5. For each catchment, compute a population-weighted mean prevalence across
   all overlapping ZIP fragments, plus estimated total population, and
   estimated people living with HIV (PLWH).
6. Optionally merge facility flow metadata (actual/design MGD) from a CWNS or
   ECHO CSV.
7. Write a CSV table of results and per-city QA maps showing catchments over
   ZIP-level prevalence choropleths.

Inputs
------
- ``--mapping-csv`` (default ``data/site_mapping.csv``) : site mapping CSV with
  columns ``city``, ``catchment_id``, ``facility_name``, ``sewershed_source``,
  ``sewershed_name_field``, ``site_id``, ``aidsvu_file``. Paths are relative
  to ``--base-dir``.
- ``--zip-boundaries`` : ZCTA polygon file (shp/geojson/gpkg), e.g. the Census
  TIGER/Line ``tl_2023_us_zcta520.shp``.
- ``--flow-csv`` (optional) : CSV with per-facility flow values (CWNS/ECHO).

Outputs
-------
- ``<out-tables>/catchment_weighted_hiv_prevalence_2023.csv`` : one row per
  catchment with weighted prevalence, estimated population, estimated PLWH,
  and (if available) facility flow values.
- ``<out-maps>/<city>_qa_map.png`` : QA map of catchments over ZIP prevalence.

Usage
-----
    python weighted_hiv_prevalence.py \\
        --base-dir . \\
        --mapping-csv data/site_mapping.csv \\
        --zip-boundaries data/ZIP/tl_2023_us_zcta520.shp \\
        --out-tables outputs/tables \\
        --out-maps outputs/maps

    python weighted_hiv_prevalence.py --inventory-only
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

# CONUS Albers equal-area; used for all geometric operations so that
# intersection areas are measured on an equal-area projection.
PROJ_CRS = 'EPSG:5070'


def _clean_colname(name: str) -> str:
    return ' '.join(str(name).replace('\n', ' ').split())


def _norm_text(value: str) -> str:
    return ''.join(ch for ch in str(value).lower() if ch.isalnum())


def _first_existing(columns: list[str], candidates: list[str]) -> str | None:
    col_lut = {c.lower(): c for c in columns}
    for cand in candidates:
        if cand.lower() in col_lut:
            return col_lut[cand.lower()]
    return None


def _detect_zip_col(gdf, preferred: str | None = None) -> str:
    if preferred and preferred in gdf.columns:
        return preferred
    candidates = ['ZCTA5CE20', 'ZCTA5CE10', 'ZIP', 'ZIP_CODE', 'GEOID10', 'GEOID20']
    for c in candidates:
        if c in gdf.columns:
            return c
    raise ValueError(
        'Could not detect ZIP/ZCTA column. Pass --zip-id-column explicitly. '
        f'Columns: {list(gdf.columns)}'
    )


def read_aidsvu_prevalence(
    aidsvu_path: Path, city: str, stable_only: bool = True
) -> pd.DataFrame:
    """Read AIDSVu ZIP-level prevalence for a given city (year 2023)."""
    df = pd.read_excel(
        aidsvu_path, sheet_name='Prevalence Data', header=3, engine='openpyxl'
    )
    df.columns = [_clean_colname(c) for c in df.columns]

    needed = [
        'Year', 'City', 'City Name', 'Zip Code',
        'ZIP Code Rate', 'ZIP Code Cases', 'ZIP Code Rate Stability',
    ]
    missing = [c for c in needed if c not in df.columns]
    if missing:
        raise ValueError(f'Missing columns in {aidsvu_path}: {missing}')

    # Keep rows for this city/year and valid 5-digit ZIP strings.
    out = df.copy()
    city_norm = _norm_text(city)
    city_name_norm = out['City Name'].astype(str).map(_norm_text)
    city_short_norm = out['City'].astype(str).map(_norm_text)
    out = out[(city_name_norm == city_norm) | (city_short_norm == city_norm)]
    out['Year'] = pd.to_numeric(out['Year'], errors='coerce')
    out = out[out['Year'] == 2023]

    out['ZIP'] = out['Zip Code'].astype(str).str.extract(r'(\d{5})', expand=False)
    out = out[out['ZIP'].notna()].copy()

    out['Prevalence'] = pd.to_numeric(out['ZIP Code Rate'], errors='coerce')
    out['Cases'] = pd.to_numeric(out['ZIP Code Cases'], errors='coerce')

    if stable_only:
        out = out[out['ZIP Code Rate Stability'].astype(str).str.upper() == 'Y']

    out = out[(out['Prevalence'] > 0) & (out['Cases'] >= 0)].copy()

    # Implied ZIP population from reported cases and rate per 100k.
    out['Implied_Population'] = out['Cases'] * 100000.0 / out['Prevalence']
    out = out[['ZIP', 'Prevalence', 'Cases', 'Implied_Population']].drop_duplicates(
        subset=['ZIP']
    )
    return out


def load_catchments_from_mapping(mapping: pd.DataFrame, base_dir: Path):
    """Load catchment polygons described by the site-mapping CSV.

    For each (city, catchment_id, facility_name, source_file, name_field)
    tuple, reads the source polygon file, selects rows by facility name,
    reprojects to ``PROJ_CRS``, and carries through population and flow
    columns when present. Multipart sources are dissolved so that each
    catchment appears as a single row.
    """
    import geopandas as gpd

    rows = []
    for (city, catchment_id, facility_name, src, name_field), grp in mapping.groupby(
        ['city', 'catchment_id', 'facility_name', 'sewershed_source', 'sewershed_name_field'],
        dropna=False,
    ):
        source_path = (base_dir / src).resolve()
        if not source_path.exists():
            raise FileNotFoundError(f'Missing sewershed source file: {source_path}')

        gdf = gpd.read_file(source_path)
        if name_field not in gdf.columns:
            raise ValueError(
                f"Name field '{name_field}' not found in {source_path}. "
                f'Columns: {list(gdf.columns)}'
            )

        sel = gdf[gdf[name_field].astype(str).str.strip() == str(facility_name).strip()].copy()
        if sel.empty:
            raise ValueError(
                f"Facility '{facility_name}' not found in {source_path} "
                f"using field '{name_field}'"
            )

        sel = sel.to_crs(PROJ_CRS)

        # Carry through EPA population columns (for optional comparison).
        for src_col, out_col in [
            ('TOTAL_RES_POPULATION_2022', 'EPA_TOTAL_RES_POPULATION_2022'),
            ('RESIDENTIAL_POP_2022', 'EPA_RESIDENTIAL_POP_2022'),
            ('Pop_2020', 'EPA_POP_2020'),
        ]:
            if src_col in sel.columns:
                sel[out_col] = pd.to_numeric(sel[src_col], errors='coerce')
            else:
                sel[out_col] = pd.NA

        sel['EPA_Expected_Population_2022'] = sel['EPA_TOTAL_RES_POPULATION_2022'].fillna(
            sel['EPA_RESIDENTIAL_POP_2022']
        )
        sel['EPA_Expected_Population_2022'] = sel['EPA_Expected_Population_2022'].fillna(
            sel['EPA_POP_2020']
        )

        # IDs used for optional flow-data joins.
        if 'CWNS_ID' in sel.columns:
            sel['CWNS_ID'] = sel['CWNS_ID'].astype(str).str.strip()
        else:
            sel['CWNS_ID'] = pd.NA
        if 'FACILITY_ID' in sel.columns:
            sel['FACILITY_ID'] = sel['FACILITY_ID'].astype(str).str.strip()
        else:
            sel['FACILITY_ID'] = pd.NA

        # If flow columns already exist in the source layer, carry them through.
        flow_col = _first_existing(
            list(sel.columns),
            [
                'ACTUAL_AVERAGE_FACILITY_FLOW_MGD',
                'ACTUAL_AVG_FLOW_MGD',
                'AVERAGE_FACILITY_FLOW_MGD',
                'AVG_FACILITY_FLOW_MGD',
                'AVG_FLOW_MGD',
                'ACTUAL_FLOW_MGD',
            ],
        )
        design_flow_col = _first_existing(
            list(sel.columns),
            [
                'DESIGN_FLOW_MGD',
                'FACILITY_DESIGN_FLOW_MGD',
                'DESIGN_FLOW',
            ],
        )
        sel['Actual_Average_Flow_MGD'] = (
            pd.to_numeric(sel[flow_col], errors='coerce') if flow_col else pd.NA
        )
        sel['Design_Flow_MGD'] = (
            pd.to_numeric(sel[design_flow_col], errors='coerce') if design_flow_col else pd.NA
        )

        site_ids = ','.join(sorted(grp['site_id'].astype(str).unique()))
        sel['City'] = city
        sel['Catchment_ID'] = catchment_id
        sel['Facility_Name'] = facility_name
        sel['Site_IDs'] = site_ids
        rows.append(
            sel[
                [
                    'City',
                    'Catchment_ID',
                    'Facility_Name',
                    'Site_IDs',
                    'EPA_Expected_Population_2022',
                    'EPA_TOTAL_RES_POPULATION_2022',
                    'EPA_RESIDENTIAL_POP_2022',
                    'EPA_POP_2020',
                    'CWNS_ID',
                    'FACILITY_ID',
                    'Actual_Average_Flow_MGD',
                    'Design_Flow_MGD',
                    'geometry',
                ]
            ]
        )

    out = pd.concat(rows, ignore_index=True)
    out = gpd.GeoDataFrame(out, geometry='geometry', crs=PROJ_CRS)
    # Dissolve multipart sources so each catchment appears as one row.
    out = out.dissolve(
        by=['City', 'Catchment_ID', 'Facility_Name', 'Site_IDs'], as_index=False
    )
    return out


def run_analysis(
    base_dir: Path,
    mapping_path: Path,
    zip_path: Path,
    zip_id_col: str | None,
    flow_csv: Path | None,
    out_tables: Path,
    out_maps: Path,
):
    """Run the full catchment-weighted prevalence analysis for all cities."""
    try:
        import geopandas as gpd
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError(
            'Missing geospatial dependencies. Install geopandas, shapely, '
            'pyproj, fiona, and matplotlib.'
        ) from exc

    mapping = pd.read_csv(mapping_path)

    zip_gdf = gpd.read_file(zip_path)
    zip_col = _detect_zip_col(zip_gdf, zip_id_col)
    zip_gdf = zip_gdf[[zip_col, 'geometry']].copy()
    zip_gdf['ZIP'] = zip_gdf[zip_col].astype(str).str.extract(r'(\d{5})', expand=False)
    zip_gdf = zip_gdf[zip_gdf['ZIP'].notna()].copy()
    zip_gdf = zip_gdf.to_crs(PROJ_CRS)
    zip_gdf['zip_area'] = zip_gdf.geometry.area

    catchments = load_catchments_from_mapping(mapping, base_dir)

    # Optional merge of per-facility flow data from a CWNS/ECHO CSV.
    if flow_csv is not None:
        if not flow_csv.exists():
            raise FileNotFoundError(f'Flow CSV not found: {flow_csv}')
        flow_df = pd.read_csv(flow_csv)
        cols = list(flow_df.columns)
        cwns_col = _first_existing(cols, ['CWNS_ID', 'CWNS ID', 'CWNS'])
        facid_col = _first_existing(cols, ['FACILITY_ID', 'Facility_ID', 'Facility ID'])
        fname_col = _first_existing(cols, ['FACILITY_NAME', 'Facility_Name', 'Facility Name'])
        city_col = _first_existing(cols, ['CITY', 'City'])
        actual_col = _first_existing(
            cols,
            [
                'ACTUAL_AVERAGE_FACILITY_FLOW_MGD',
                'ACTUAL_AVERAGE_FLOW_MGD',
                'ACTUAL_AVG_FLOW_MGD',
                'AVERAGE_FACILITY_FLOW_MGD',
                'AVG_FACILITY_FLOW_MGD',
                'AVG_FLOW_MGD',
                'Actual Average Facility Flow (MGD)',
            ],
        )
        design_col = _first_existing(
            cols,
            ['DESIGN_FLOW_MGD', 'Design Flow (MGD)', 'FACILITY_DESIGN_FLOW_MGD'],
        )
        if actual_col is None and design_col is None:
            raise ValueError(
                'Flow CSV must include an actual/design flow column. '
                "Expected names like 'ACTUAL_AVERAGE_FACILITY_FLOW_MGD' or "
                "'Design Flow (MGD)'."
            )

        flow_keep = pd.DataFrame()
        flow_keep['CWNS_ID'] = (
            flow_df[cwns_col].astype(str).str.strip() if cwns_col else pd.NA
        )
        flow_keep['FACILITY_ID'] = (
            flow_df[facid_col].astype(str).str.strip() if facid_col else pd.NA
        )
        flow_keep['Facility_Name'] = (
            flow_df[fname_col].astype(str).str.strip() if fname_col else pd.NA
        )
        flow_keep['City'] = (
            flow_df[city_col].astype(str).str.strip() if city_col else pd.NA
        )
        flow_keep['Actual_Average_Flow_MGD_CSV'] = (
            pd.to_numeric(flow_df[actual_col], errors='coerce') if actual_col else pd.NA
        )
        flow_keep['Design_Flow_MGD_CSV'] = (
            pd.to_numeric(flow_df[design_col], errors='coerce') if design_col else pd.NA
        )

        catch = catchments.copy()
        merged = catch.merge(
            flow_keep[[
                'CWNS_ID', 'FACILITY_ID',
                'Actual_Average_Flow_MGD_CSV', 'Design_Flow_MGD_CSV',
            ]],
            on=['CWNS_ID', 'FACILITY_ID'],
            how='left',
        )
        fallback = catch.merge(
            flow_keep[[
                'Facility_Name', 'City',
                'Actual_Average_Flow_MGD_CSV', 'Design_Flow_MGD_CSV',
            ]],
            on=['Facility_Name', 'City'],
            how='left',
        )
        merged['Actual_Average_Flow_MGD'] = (
            pd.to_numeric(merged['Actual_Average_Flow_MGD'], errors='coerce')
            .fillna(pd.to_numeric(merged['Actual_Average_Flow_MGD_CSV'], errors='coerce'))
            .fillna(pd.to_numeric(fallback['Actual_Average_Flow_MGD_CSV'], errors='coerce'))
        )
        merged['Design_Flow_MGD'] = (
            pd.to_numeric(merged['Design_Flow_MGD'], errors='coerce')
            .fillna(pd.to_numeric(merged['Design_Flow_MGD_CSV'], errors='coerce'))
            .fillna(pd.to_numeric(fallback['Design_Flow_MGD_CSV'], errors='coerce'))
        )
        catchments = merged.drop(
            columns=['Actual_Average_Flow_MGD_CSV', 'Design_Flow_MGD_CSV'],
            errors='ignore',
        )

    results = []

    for city in sorted(mapping['city'].unique()):
        aidsvu_rel = mapping.loc[mapping['city'] == city, 'aidsvu_file'].iloc[0]
        aidsvu_path = (base_dir / aidsvu_rel).resolve()
        if not aidsvu_path.exists():
            raise FileNotFoundError(f'Missing AIDSVu file for {city}: {aidsvu_path}')

        prev = read_aidsvu_prevalence(aidsvu_path, city=city, stable_only=True)

        city_catch = catchments[catchments['City'] == city].copy()
        city_zip = zip_gdf.merge(prev, on='ZIP', how='inner')

        if city_zip.empty:
            print(f'[WARN] No ZIP boundary matches with prevalence rows for city: {city}')
            continue

        # Area-weighted intersection: each fragment of a ZIP that falls inside
        # a catchment contributes a population share proportional to its area.
        inter = gpd.overlay(city_catch, city_zip, how='intersection', keep_geom_type=True)
        if inter.empty:
            print(f'[WARN] No geometric overlap between catchments and ZIPs for city: {city}')
            continue

        inter['intersection_area'] = inter.geometry.area
        inter['frac_area'] = inter['intersection_area'] / inter['zip_area']
        inter['est_pop_fragment'] = inter['frac_area'] * inter['Implied_Population']
        inter = inter[inter['est_pop_fragment'] > 0].copy()

        grouped = (
            inter.groupby(
                ['City', 'Catchment_ID', 'Facility_Name', 'Site_IDs'], dropna=False
            )
            .apply(
                lambda g: pd.Series(
                    {
                        'Weighted_Mean_Prevalence': (
                            (g['Prevalence'] * g['est_pop_fragment']).sum()
                            / g['est_pop_fragment'].sum()
                        ),
                        'Total_Estimated_Population': g['est_pop_fragment'].sum(),
                        'Number_of_ZIPs_Overlapping': g['ZIP'].nunique(),
                        'EPA_Expected_Population_2022': (
                            g['EPA_Expected_Population_2022'].dropna().iloc[0]
                            if g['EPA_Expected_Population_2022'].notna().any()
                            else pd.NA
                        ),
                        'EPA_TOTAL_RES_POPULATION_2022': (
                            g['EPA_TOTAL_RES_POPULATION_2022'].dropna().iloc[0]
                            if g['EPA_TOTAL_RES_POPULATION_2022'].notna().any()
                            else pd.NA
                        ),
                        'EPA_RESIDENTIAL_POP_2022': (
                            g['EPA_RESIDENTIAL_POP_2022'].dropna().iloc[0]
                            if g['EPA_RESIDENTIAL_POP_2022'].notna().any()
                            else pd.NA
                        ),
                        'EPA_POP_2020': (
                            g['EPA_POP_2020'].dropna().iloc[0]
                            if g['EPA_POP_2020'].notna().any()
                            else pd.NA
                        ),
                        'Actual_Average_Flow_MGD': (
                            g['Actual_Average_Flow_MGD'].dropna().iloc[0]
                            if g['Actual_Average_Flow_MGD'].notna().any()
                            else pd.NA
                        ),
                        'Design_Flow_MGD': (
                            g['Design_Flow_MGD'].dropna().iloc[0]
                            if g['Design_Flow_MGD'].notna().any()
                            else pd.NA
                        ),
                        'AIDSVu_to_EPA_Pop_Ratio': (
                            g['est_pop_fragment'].sum()
                            / g['EPA_Expected_Population_2022'].dropna().iloc[0]
                            if g['EPA_Expected_Population_2022'].notna().any()
                            and g['EPA_Expected_Population_2022'].dropna().iloc[0]
                            not in (0, 0.0)
                            else pd.NA
                        ),
                        'Weighting_Method': (
                            'Population-weighted (implied population from '
                            'AIDSVu cases/rate; area-fragmented)'
                        ),
                    }
                )
            )
            .reset_index()
        )
        results.append(grouped)

        # Per-city QA map: catchment boundaries over ZIP prevalence choropleth.
        fig, ax = plt.subplots(1, 1, figsize=(11, 9))
        city_zip.plot(
            column='Prevalence', ax=ax, legend=True,
            cmap='OrRd', edgecolor='gray', linewidth=0.3,
        )
        city_catch.boundary.plot(ax=ax, color='black', linewidth=1.5)
        ax.set_title(f'{city}: Catchments over ZIP HIV prevalence (AIDSVu 2023)')
        ax.set_axis_off()
        fig.tight_layout()
        out_maps.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_maps / f"{city.lower().replace(' ', '_')}_qa_map.png", dpi=300)
        plt.close(fig)

    out_tables.mkdir(parents=True, exist_ok=True)
    if results:
        final = pd.concat(results, ignore_index=True)
        final = final.sort_values(['City', 'Catchment_ID']).reset_index(drop=True)

        # Estimated people living with HIV (PLWH) using each population source.
        final['Estimated_PLWH_AIDSVuPop'] = (
            pd.to_numeric(final['Weighted_Mean_Prevalence'], errors='coerce')
            * pd.to_numeric(final['Total_Estimated_Population'], errors='coerce')
            / 100000.0
        )
        final['Estimated_PLWH_EPAPop'] = (
            pd.to_numeric(final['Weighted_Mean_Prevalence'], errors='coerce')
            * pd.to_numeric(final['EPA_Expected_Population_2022'], errors='coerce')
            / 100000.0
        )
        # Primary PLWH estimate used for downstream correlation analyses.
        final['Estimated_PLWH'] = final['Estimated_PLWH_AIDSVuPop']
        final['Estimated_PLWH_Primary_Source'] = (
            'AIDSVu area-fragmented estimated population'
        )

        final.to_csv(out_tables / 'catchment_weighted_hiv_prevalence_2023.csv', index=False)
        print(f"Wrote: {out_tables / 'catchment_weighted_hiv_prevalence_2023.csv'}")
    else:
        print('No results generated. Check inputs and overlaps.')


def print_inventory(base_dir: Path, mapping_path: Path, zip_path: Path):
    """Print a table of required input files and whether each is present."""
    mapping = pd.read_csv(mapping_path)

    rows = []
    needed = set(mapping['sewershed_source'].tolist() + mapping['aidsvu_file'].tolist())
    needed.add(
        str(zip_path.relative_to(base_dir))
        if zip_path.is_absolute() and str(zip_path).startswith(str(base_dir))
        else str(zip_path)
    )

    for rel in sorted(needed):
        abs_path = (
            (base_dir / rel).resolve() if not Path(rel).is_absolute() else Path(rel)
        )
        status = 'Have' if abs_path.exists() else 'Missing'
        rows.append(
            {'Needed_File': rel, 'Status': status, 'Absolute_Path': str(abs_path)}
        )

    inv = pd.DataFrame(rows)
    print(inv.to_string(index=False))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            'Compute catchment-level weighted HIV prevalence from AIDSVu '
            'ZIP-level rates.'
        )
    )
    parser.add_argument(
        '--base-dir', default='.',
        help='Base directory for relative paths (default: current working directory)',
    )
    parser.add_argument(
        '--mapping-csv', default='data/site_mapping.csv',
        help='Site mapping CSV path relative to base-dir',
    )
    parser.add_argument(
        '--zip-boundaries',
        default='data/ZIP/tl_2023_us_zcta520.shp',
        help='ZIP/ZCTA boundary file (shp/geojson/gpkg) relative to base-dir',
    )
    parser.add_argument(
        '--zip-id-column', default=None,
        help='Optional ZIP ID column if not auto-detected',
    )
    parser.add_argument(
        '--flow-csv', default=None,
        help=(
            'Optional CSV with facility flow values from CWNS/ECHO. '
            'If provided, the script merges Actual_Average_Flow_MGD and '
            'Design_Flow_MGD.'
        ),
    )
    parser.add_argument(
        '--out-tables', default='outputs/tables',
        help='Output table folder relative to base-dir',
    )
    parser.add_argument(
        '--out-maps', default='outputs/maps',
        help='Output maps folder relative to base-dir',
    )
    parser.add_argument(
        '--inventory-only', action='store_true',
        help='Only print required file inventory and exit',
    )
    return parser.parse_args()


def main():
    args = parse_args()
    base_dir = Path(args.base_dir).resolve()
    script_base_dir = Path(__file__).resolve().parents[1]

    # If called from outside the script's folder and default relative paths
    # don't resolve under the current directory, fall back to the script's
    # parent directory so defaults still work.
    if (
        args.base_dir == '.'
        and not (base_dir / args.mapping_csv).exists()
        and (script_base_dir / args.mapping_csv).exists()
    ):
        base_dir = script_base_dir

    mapping_path = (base_dir / args.mapping_csv).resolve()
    zip_path = (base_dir / args.zip_boundaries).resolve()
    flow_csv = (base_dir / args.flow_csv).resolve() if args.flow_csv else None
    out_tables = (base_dir / args.out_tables).resolve()
    out_maps = (base_dir / args.out_maps).resolve()

    if not mapping_path.exists():
        raise FileNotFoundError(f'Missing mapping CSV: {mapping_path}')

    if args.inventory_only:
        print_inventory(base_dir, mapping_path, zip_path)
        return

    run_analysis(
        base_dir, mapping_path, zip_path, args.zip_id_column,
        flow_csv, out_tables, out_maps,
    )


if __name__ == '__main__':
    main()
