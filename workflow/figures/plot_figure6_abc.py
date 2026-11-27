"""Rearrange the approved Figure 6 using frozen score and plot tables.

Text, cell geometry and column order are the only figure changes. All values
and colours are bound to the accepted Figure 6 and release tables by exact keys.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import csv
import gzip
import json
import math
import shutil
import subprocess

import pdfplumber
from PIL import Image
from reportlab.lib.colors import Color
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

GROUPS = {
    "TAM": (2, 3, 4, 5, 6, 7, 8, 9, 11),
    "Fibroblast": (1, 2, 3, 4, 5),
    "Epithelial": (2, 3, 10, 14),
    "T_cell": (1, 2, 3, 4, 5, 6),
    "B_cell": (1, 3, 4),
    "Endothelial": (1, 2, 3),
}
COLUMNS = tuple((lineage, f"GEP{gep}") for lineage, genes in GROUPS.items() for gep in genes)
OLD_C = tuple(key for key in COLUMNS if key[0] != "B_cell")
OLD_D = tuple(key for key in COLUMNS if key[0] == "B_cell")
ABBREVIATIONS = ("TAM", "Fib", "Epi", "T", "B", "Endo")
STRATEGIES = ("Genetic", "Inflammation-associated", "ETBF + genetic", "Transplantation")
MAJOR = {
    "Epithelial": ("Epithelial", (0.863, 0.682, 0.678)),
    "Myeloid": ("Myeloid", (0.816, 0.435, 0.11)),
    "Granulocyte": ("Granulocyte", (0.69, 0.71, 0.4)),
    "T_NK": ("T / NK", (0.404, 0.69, 0.749)),
    "B_cell": ("B cell", (0.439, 0.569, 0.725)),
    "Plasma_cell": ("Plasma cell", (0.686, 0.749, 0.871)),
    "Stromal": ("Stromal", (0.369, 0.584, 0.408)),
    "Endothelial": ("Endothelial", (0.424, 0.314, 0.596)),
    "Mast_cell": ("Mast cell", (0.545, 0.424, 0.392)),
    "Tumor_like": ("Tumor-like", (0.639, 0.298, 0.475)),
    "Unresolved": ("Unresolved", (0.761, 0.761, 0.761)),
}
INK = (0.110, 0.125, 0.133)
RULE = (0.45, 0.49, 0.52)
DASH = (0.573, 0.588, 0.592)
NA_RGB = (0.957, 0.957, 0.957)
FACE, BOLD = "Arial", "ArialBold"
FIXED = "fixed_human_reference_robust_z"
MODEL_KEY = ("model_uid", "lineage", "GEP")
RELEASE_TOL = 1e-12
HEAT_WIDTH, GROUP_GAP = 14.8, 3.2


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def tab(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def index(rows, fields):
    keyed = {tuple(row[k] for k in fields): row for row in rows}
    require(len(keyed) == len(rows), f"Duplicate keys: {fields}")
    return keyed


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def score(value):
    if value in {"", "NA", "NaN", "nan"}:
        return None
    x = float(value)
    require(math.isfinite(x), f"Non-finite score {value}")
    return x


def uids(value):
    return set(value.split(";")) - {"", "NA"}


def flag(value):
    require(value in {"True", "False"}, f"Unexpected Boolean {value}")
    return value == "True"


def geometry(row):
    return tuple(float(row[f]) for f in ("x_pt", "top_pt", "width_pt", "height_pt"))


def fill(row):
    return tuple(float(row[f]) for f in ("red", "green", "blue"))


def column_map():
    prior = {(lineage, gep): (panel, column) for panel, keys in (("c", OLD_C), ("d", OLD_D))
             for column, (lineage, gep) in enumerate(keys, 1)}
    return [
        dict(old_panel=prior[key][0], old_panel_column=prior[key][1],
             new_c_column=i, lineage=key[0], GEP=key[1])
        for i, key in enumerate(COLUMNS, 1)
    ]


def verified_data(inputs):
    order = sorted(tab(inputs["model_order"]), key=lambda r: int(r["new_row"]))
    models = {r["model_uid"]: r for r in order}
    model_keys = set(models)
    require(len(order) == len(models) == 17 and [int(r["new_row"]) for r in order] == list(range(1, 18)),
            "Frozen 17-model display order")
    require(sum(int(r["sample_records"]) for r in order) == 63 and
            sum(int(r["retained_cells"]) for r in order) == 283039,
            "Frozen sample and cell-count denominators")

    composition = index(tab(inputs["composition"]), ("model_uid", "major"))
    coverage = index(tab(inputs["coverage"]), ("model_uid", "lineage"))
    previous_c = index(tab(inputs["old_c"]), MODEL_KEY)
    previous_d = index(tab(inputs["old_d"]), MODEL_KEY)
    primary = index(tab(inputs["main_models"]), MODEL_KEY)
    old_marks = index(tab(inputs["old_marks"]), ("panel", "model_uid", "item"))
    first_model = order[0]["model_uid"]
    for panel, expected in (("c", OLD_C), ("d", OLD_D)):
        old_left_to_right = sorted((r for (p, m, _), r in old_marks.items() if p == panel and m == first_model),
                                   key=lambda r: geometry(r)[0])
        require(tuple(tuple(r["item"].split("/")) for r in old_left_to_right) == expected,
                f"Column map bound to previous panel {panel}'s audited x coordinates")
    model_grid = {(m, lineage, gep) for m in model_keys for lineage, gep in COLUMNS}
    require(set(primary) == model_grid and set(previous_c) | set(previous_d) == model_grid and
            not (set(previous_c) & set(previous_d)) and len(model_grid) == 510,
            "All 510 model/lineage/GEP keys are present and unique")
    require(set(composition) == {(m, group) for m in model_keys for group in MAJOR},
            "Frozen cell composition key grid")
    require(set(coverage) == {(m, group) for m in model_keys for group in GROUPS},
            "Frozen coverage key grid")

    sample = tab(inputs["main_samples"])
    require(len(index(sample, ("dataset_uid", "sample_uid", "lineage", "GEP"))) == 2280,
            "Unique primary sample–GEP keys")
    scoped = [r for r in sample if flag(r["figure6_tumor_scope"])]
    require(len(scoped) == 1890 and len({(r["dataset_uid"], r["sample_uid"]) for r in scoped}) == 63,
            "Figure 6's 63 tumour sample records")
    sample_roster = defaultdict(set)
    finite_uid = defaultdict(set)
    finite_sample_keys = set()
    for r in scoped:
        model, lineage, gep = (r[k] for k in MODEL_KEY)
        key = model, lineage, gep
        require(key in model_grid and r["tissue_status"] == "Tumor" and r["dataset_uid"] == models[model]["dataset_uid"],
                f"Frozen tumour-sample join: {key}")
        finite = score(r["calibrated_score"]) is not None
        require(finite == flag(r["calibrated_available"]) and r["calibration_method"] == FIXED and
                finite == (r["calibration_status"] == "AVAILABLE"), f"Frozen sample availability: {key}")
        sample_roster[model].add(r["sample_uid"])
        if finite:
            finite_sample_keys.add((model, lineage, gep, r["sample_uid"]))
            finite_uid[key].add(r["sample_uid"])
    require(len(finite_sample_keys) == 1463, "Frozen 1,463 finite tumour sample–GEP positions")
    require(all(len(sample_roster[m]) == int(row["sample_records"]) for m, row in models.items()),
            "Frozen model sample denominators")

    prior_mark_keys = set()
    for (model, category), r in composition.items():
        fraction = float(r["mean_sample_fraction"])
        require(r["dataset_uid"] == models[model]["dataset_uid"] and
                r["n_sample_records"] == models[model]["sample_records"], f"Composition metadata: {model}/{category}")
        if fraction > 0:
            key = "a", model, category
            mark = old_marks[key]
            require(mark["value"] == r["mean_sample_fraction"] and fill(mark) == MAJOR[category][1],
                    f"Exact prior composition value and fill: {key}")
            prior_mark_keys.add(key)

    for (model, lineage), r in coverage.items():
        key = "b", model, lineage
        available = int(r["n_available_sample_records"])
        require(r["display_count"] == (str(available) if int(r["n_source_sample_records"]) else "NA") and
                r["display_count"] == old_marks[key]["value"] and r["calibration_method"] == FIXED and
                r["order"] == models[model]["new_row"] and r["display_label"] == models[model]["display_label"],
                f"Exact prior coverage count/status: {key}")
        require(all(finite_uid[model, lineage, gep] == uids(r["available_sample_UIDs"])
                    for test_lineage, gep in COLUMNS if test_lineage == lineage),
                f"Coverage and sample roster bindings: {key}")
        require(len(uids(r["available_sample_UIDs"])) == available, f"Coverage count: {key}")
        prior_mark_keys.add(key)

    totals = {lineage: sum(int(coverage[m, lineage]["n_available_sample_records"]) for m in model_keys)
              for lineage in GROUPS}
    require(list(totals.values()) == [59, 19, 63, 60, 44, 31], "Coverage totals")
    apc = "Apc_intracolonic"
    apc_counts = [coverage[apc, lineage]["display_count"] for lineage in GROUPS]
    require(apc_counts == ["4", "0", "4", "4", "4", "1"] and models[apc]["display_label"] == "Apc" and
            models[apc]["sample_records"] == "4", "Apc (4) row")

    c_rows, errors, b_models = [], [], set()
    b_available = 0
    for model in models:
        for new_col, (lineage, gep) in enumerate(COLUMNS, 1):
            key = model, lineage, gep
            ref = primary[key]
            is_b = lineage == "B_cell"
            prior = previous_d[key] if is_b else previous_c[key]
            value_text = prior["model_median_rZ"] if is_b else prior["display_median"]
            value, accepted = score(value_text), score(ref["model_median_all_available_samples"])
            ref_available = int(ref["n_sample_records_available"])
            key_mark = "d" if is_b else "c", model, f"{lineage}/{gep}"
            require(old_marks[key_mark]["value"] == value_text, f"Exact prior heatmap value: {key}")
            require((value is None) == (accepted is None) == (ref_available == 0) and
                    ref["calibration_method"] == FIXED and ref["figure6_order"] == models[model]["new_row"] and
                    ref["model_label"] == models[model]["display_label"] and
                    ref["dataset_uid"] == models[model]["dataset_uid"] and
                    ref_available == len(finite_uid[key]) and uids(ref["available_sample_UIDs"]) == finite_uid[key],
                    f"Approved value state and roster: {key}")
            require(int(prior["n_available_sample_records" if is_b else "n_finite_sample_records"]) == ref_available and
                    uids(prior["available_sample_UIDs" if is_b else "finite_score_sample_UIDs"]) == finite_uid[key],
                    f"Exact previous finite-sample membership: {key}")
            if value is not None:
                errors.append(abs(value - accepted))
                if is_b:
                    b_models.add(model)
                    b_available += 1
            c_rows.append(dict(model_uid=model, model_label=ref["model_label"], figure6_row=ref["figure6_order"],
                               lineage=lineage, GEP=gep, new_c_column=new_col, model_median_rZ=value_text,
                               score_state="NA" if value is None else "available",
                               n_available_sample_records=ref_available, available_sample_UIDs=ref["available_sample_UIDs"],
                               n_source_sample_records=ref["n_lineage_raw"], calibration_method=FIXED,
                               unavailable_status_counts=ref["unavailable_status_counts"]))
            prior_mark_keys.add(key_mark)
    require(len(errors) == 486 and max(errors) <= RELEASE_TOL and len(b_models) == 14 and b_available == 42,
            "Approved model-score equality at release precision and B-cell model coverage")
    require(prior_mark_keys == set(old_marks), "All previous plotted marks have a verified data key")
    qa = dict(models=17, tumour_sample_records=63, available_sample_GEP_positions=1463,
              sample_GEP_positions=1890, GEP_columns=30, available_model_GEP_positions=486,
              model_GEP_positions=510, B_cell_available_sample_records=44, B_cell_available_models=14,
              prior_a_panel_records_exact=187, prior_b_panel_records_exact=102, prior_c_d_scores_exact=510,
              prior_c_d_availability_exact=510, model_summary_max_absolute_difference=max(errors),
              preexisting_model_summary_precision_tolerance=RELEASE_TOL,
              coverage_counts=totals, Apc_4_display_counts=[int(v) for v in apc_counts],
              true_zero_model_scores=sum(score(r["model_median_rZ"]) == 0 for r in c_rows),
              scores_outside_colour_limits=sum(abs(value) > 4 for r in c_rows if
                                                (value := score(r["model_median_rZ"])) is not None))
    return order, composition, coverage, c_rows, old_marks, qa


class Drawing:
    """Place vector rectangles and text in top-origin page coordinates."""

    def __init__(self, path, width, height):
        self.path, self.width, self.height = path, width, height
        self.pdf = Canvas(str(path), pagesize=(width, height),
                          initialFontName=FACE, invariant=1, pageCompression=1)
        self.pdf.setTitle("Figure 6. Recovered cell composition and human-reference programme profiles")
        self.marks = []
        self.text_bounds = []

    def rect(self, x, y, w, h, colour):
        self.pdf.setFillColor(Color(*colour))
        self.pdf.rect(x, self.height - y - h, w, h, stroke=0, fill=1)

    def mark(self, panel, model, item, value, box, colour):
        x, y, w, h = box
        self.rect(x, y, w, h, colour)
        self.marks.append(dict(panel=panel, model_uid=model, item=item, value=value, x_pt=x, top_pt=y,
                               width_pt=w, height_pt=h, red=colour[0], green=colour[1], blue=colour[2]))

    def line(self, x0, y0, x1, y1, colour=RULE, width=0.45):
        self.pdf.setStrokeColor(Color(*colour))
        self.pdf.setLineWidth(width)
        self.pdf.line(x0, self.height-y0, x1, self.height-y1)

    def label(self, x, y, text, align="left", panel_letter=False):
        face, size = (BOLD, 18) if panel_letter else (FACE, 11)
        self.pdf.setFont(face, size)
        self.pdf.setFillColor(Color(*INK))
        draw = {"left": self.pdf.drawString, "center": self.pdf.drawCentredString, "right": self.pdf.drawRightString}
        draw[align](x, self.height-y, text)
        width = pdfmetrics.stringWidth(text, face, size)
        left = {"left": x, "center": x-width/2, "right": x-width}[align]
        ascent, descent = pdfmetrics.getAscentDescent(face, size)
        self.text_bounds.append(dict(text=text, x0=left, x1=left+width, top=y-ascent, bottom=y-descent,
                                     font=face, size=size, baseline=y))

    def missing(self, x, middle, width):
        self.line(x+width*.33, middle, x+width*.67, middle, DASH, .60)

    def save(self):
        self.pdf.showPage()
        self.pdf.save()


def rZ_colour(value, lookup):
    if value is None:
        return NA_RGB
    return lookup[min(255, max(0, int((value + 4.0) / 8.0 * 256)))]


def draw(inputs, font_dir, output):
    order, composition, coverage, c_rows, old_marks, qa = verified_data(inputs)
    heat = index(c_rows, MODEL_KEY)
    pdfmetrics.registerFont(TTFont(FACE, str(font_dir/"Arial.ttf")))
    pdfmetrics.registerFont(TTFont(BOLD, str(font_dir/"Arial Bold.ttf")))
    with pdfplumber.open(inputs["layout"]) as baseline:
        require(len(baseline.pages) == 1, "Expected one baseline figure")
        page = baseline.pages[0]
        y_bar = 381.724
        lookup = [r["non_stroking_color"] for r in sorted(
            [r for r in page.rects if abs(r["top"]-y_bar) < .001 and r["fill"]], key=lambda r: r["x0"])]
        require(len(lookup) == 256 and lookup[0] == (0.212, .42, .565) and lookup[-1] == (.651, .322, .286),
                "Exact approved 256-entry rZ colour lookup")
        require(rZ_colour(0., lookup) == lookup[128] != rZ_colour(None, lookup) and
                rZ_colour(-5., lookup) == lookup[0] and rZ_colour(5., lookup) == lookup[-1],
                "A true zero uses the centre colour; saturation is drawing-only")
        page_height = page.height

    # Keep the accepted model-label and composition positions. Give b's longer labels more room.
    a_left, a_right = 195.837, 283.703
    b_widths = dict(zip(GROUPS, (24, 20, 20, 15.2, 15.2, 26.2), strict=True))
    b_left = 290.781
    b_x = {}
    x = b_left
    for lineage, width in b_widths.items():
        b_x[lineage] = x
        x += width
    c_left = x + 12.4
    c_x, group_spans = {}, {}
    x = c_left
    for lineage, geps in GROUPS.items():
        begin = x
        for gep in geps:
            c_x[lineage, f"GEP{gep}"] = x
            x += HEAT_WIDTH
        group_spans[lineage] = (begin, x)
        if lineage != "Endothelial":
            x += GROUP_GAP
    c_right = x
    p = Drawing(output/"Figure6_primary_rZ_abc.pdf", c_right+13, page_height)
    for letter, x in (("a",73.826), ("b",b_left), ("c",c_left)):
        p.label(x, 20.3, letter, panel_letter=True)

    p.label(7, 47.25, "Modelling")
    p.label(7, 58.1, "strategy")
    p.label(191.1, 52.1, "Model (samples)", "right")
    for lineage, abbrev in zip(GROUPS, ABBREVIATIONS, strict=True):
        p.label(b_x[lineage]+b_widths[lineage]/2, 52.1, abbrev, "center")
    for (lineage, gep), x in c_x.items():
        p.label(x+HEAT_WIDTH/2, 52.1, gep[3:], "center")
    for lineage, (begin, end) in group_spans.items():
        p.label((begin+end)/2, 32.7, lineage.replace("_", " "), "center")
        p.line(begin+1.3, 37.4, end-1.3, 37.4, width=.35)

    row_by_model = {}
    old_a_y_moves = []
    for alias in order:
        model = alias["model_uid"]
        _, row_top, _, row_height = geometry(old_marks["b",model,"TAM"])
        middle = row_top+row_height/2
        row_by_model[model] = (row_top, row_height)
        p.label(191.1, middle+4, f"{alias['display_label']} ({alias['sample_records']})", "right")

        for major in MAJOR:
            fraction = composition[model,major]["mean_sample_fraction"]
            if float(fraction) > 0:
                old = old_marks["a",model,major]
                x, previous_top, width, height = geometry(old)
                top = middle-height/2
                old_a_y_moves.append(abs(top-previous_top))
                p.mark("a", model, major, fraction, (x, top, width, height), fill(old))

        for lineage in GROUPS:
            raw = coverage[model,lineage]["display_count"]
            x, width = b_x[lineage], b_widths[lineage]
            p.mark("b", model, lineage, raw, (x, row_top, width, row_height), fill(old_marks["b",model,lineage]))
            if raw == "NA":
                p.missing(x, middle, width)
            else:
                p.label(x+width/2, middle+4.0, raw, "center")

        for lineage, gep in COLUMNS:
            raw = heat[model,lineage,gep]["model_median_rZ"]
            value = score(raw)
            x = c_x[lineage, gep]
            old = old_marks[("d" if lineage == "B_cell" else "c"),model,f"{lineage}/{gep}"]
            colour = rZ_colour(value, lookup)
            require(colour == fill(old), f"Heatmap colour identity for {model}/{lineage}/{gep}")
            p.mark("c", model, f"{lineage}/{gep}", raw, (x, row_top, HEAT_WIDTH, row_height), colour)
            if value is None:
                p.missing(x, middle, HEAT_WIDTH)

    for group, label in enumerate(STRATEGIES, 1):
        member = [r for r in order if int(r["group_order"]) == group]
        numbers = [int(r["new_row"]) for r in member]
        require(numbers == list(range(numbers[0], numbers[-1]+1)) and
                all(r["figure_group_label"] == label for r in member), f"Frozen group boundary: {group}")
        first, last = (r["model_uid"] for r in (member[0], member[-1]))
        top_y, first_height = row_by_model[first]
        last_y, last_height = row_by_model[last]
        first_bar_h = next(geometry(mark)[3] for (panel, model, _), mark in old_marks.items() if panel=="a" and model==first)
        last_bar_h = next(geometry(mark)[3] for (panel, model, _), mark in old_marks.items() if panel=="a" and model==last)
        top = top_y+(first_height-first_bar_h)/2
        bottom = last_y+(last_height+last_bar_h)/2
        middle = (top+bottom)/2
        p.line(86.7, top, 86.7, bottom)
        p.line(83.9, top, 86.7, top)
        p.line(83.9, bottom, 86.7, bottom)
        if label == "Inflammation-associated":
            p.label(7, middle+3.9-5.5, "Inflammation-")
            p.label(7, middle+3.9+5.5, "associated")
        else:
            p.label(7, middle+3.9, label)

    for percent in (0, 50, 100):
        x = a_left+(a_right-a_left)*percent/100
        p.line(x, 376.0, x, 379.6, width=.35)
        p.label(x, 390.7, str(percent), "center")
    p.label((a_left+a_right)/2, 406.15, "Mean sample fraction (%)", "center")
    p.rect(362.5, 383.3, 13.2, 11.2, NA_RGB)
    p.missing(362.5, 388.9, 13.2)
    p.label(381.0, 393.4, "NA")

    centre = (c_left+c_right)/2
    bar_size, bar_height = 141.0, 6.871
    bar_step = bar_size/256
    for i, colour in enumerate(lookup):
        p.rect(centre-bar_size/2+bar_step*i, y_bar, bar_step+(0.16 if i < 255 else 0), bar_height, colour)
    for x, label in ((centre-bar_size/2, "−4"), (centre, "0"), (centre+bar_size/2, "4")):
        p.line(x, y_bar+bar_height, x, y_bar+bar_height+2.2, width=.35)
        p.label(x, 402.7, label, "center")
    p.label(centre, 418.0, "Human-reference rZ", "center")

    # Keep the same legend vocabulary, swatches and layout, centred under the wider set of panels.
    legend_shift = (p.width-819.449)/2
    legx = (157.1,245.8,344.1,447.2,549.2,648.7)
    p.label(99.0+legend_shift, 445.05, "Cell type")
    for j, (label, colour) in enumerate(MAJOR.values()):
        x, y = legx[j%6]+legend_shift, 437.4+15.6*(j//6)
        p.rect(x, y, 10.9, 8.9, colour)
        p.label(x+15.4, y+8.05, label)

    p.save()
    layout_checks(p, order, b_x, b_widths, group_spans, c_x, qa)
    source_dir, qa_dir = output/"Source_Data", output/"QA"
    source_dir.mkdir(exist_ok=True)
    qa_dir.mkdir(exist_ok=True)
    for key, filename in (("composition", "Panel_a_recovered_cell_composition.tsv"),
                          ("coverage", "Panel_b_primary_rZ_coverage.tsv"),
                          ("model_order", "Figure6_model_order_final.tsv")):
        shutil.copyfile(inputs[key], source_dir/filename)
        require(digest(source_dir/filename) == digest(inputs[key]), f"Frozen source copy: {key}")
    write_table(source_dir/"Panel_c_primary_rZ_30GEP.tsv", c_rows)
    write_table(source_dir/"Figure6c_column_map.tsv", column_map())
    write_table(qa_dir/"Figure6_plotted_data_marks.tsv", p.marks)
    new_heat = index(tab(source_dir/"Panel_c_primary_rZ_30GEP.tsv"), MODEL_KEY)
    require(new_heat == {tuple(str(r[k]) for k in MODEL_KEY): {k: str(v) for k, v in r.items()} for r in c_rows},
            "Full readback of written c source data")
    qa.update(
        previous_a_panel_vertical_centre_adjustment_max_pt=max(old_a_y_moves),
        same_cell_colours_as_baseline=Counter(r["panel"] for r in p.marks),
        rZ_colour_lookup_size=len(lookup), layout_pt=[p.width, p.height], shared_rZ_display_limits=[-4, 0, 4],
        input_SHA256={k: {"filename":v.name, "sha256":digest(v)} for k,v in inputs.items()},
        source_data_SHA256={v.name:digest(v) for v in sorted(source_dir.glob("*.tsv"))},
    )
    return p, qa


def layout_checks(p, order, b_x, b_widths, group_spans, c_x, qa):
    for bounds in p.text_bounds:
        require(0 <= bounds["x0"] <= bounds["x1"] <= p.width and
                0 <= bounds["top"] <= bounds["bottom"] <= p.height, f"Text cropped: {bounds}")
    for i, left in enumerate(p.text_bounds):
        for right in p.text_bounds[i+1:]:
            h = min(left["x1"], right["x1"])-max(left["x0"], right["x0"])
            v = min(left["bottom"], right["bottom"])-max(left["top"], right["top"])
            require(min(h, v) <= .1, f"Overlapping labels: {left['text']} / {right['text']}")

    vector_counts = Counter(r["panel"] for r in p.marks)
    require(vector_counts == {"a":156, "b":102, "c":510}, "Vector data mark counts")
    centres = defaultdict(list)
    for mark in p.marks:
        centres[mark["model_uid"]].append(mark["top_pt"]+mark["height_pt"]/2)
    max_row_error = max(max(points)-min(points) for points in centres.values())
    require(len(centres) == len(order) and max_row_error < 1e-10, "Model rows align across all panels")

    with pdfplumber.open(p.path) as actual:
        require(len(actual.pages)==1, "Expected one PDF page")
        page = actual.pages[0]
        font_counts = Counter((g["fontname"].split("+")[-1], round(g["size"],3)) for g in page.chars)
        require(set(font_counts) == {("ArialMT", 11.0), ("Arial-BoldMT",18.0)}, "Effective PDF font and size")
        require([g["text"] for g in page.chars if round(g["size"],3)==18.0] == ["a","b","c"],
                "Exactly three bold panel letters")
        require(not page.images, "Figure data and labels remain PDF vectors")
        require(page.extract_text().count("Human-reference rZ") == 1 and "Conditional percentile" not in page.extract_text(),
                "Single shared rZ scale")
        words = page.extract_words(x_tolerance=1)
        def word(text, centre, top):
            matches = [w for w in words if w["text"] == text and abs((w["x0"]+w["x1"])/2-centre)<.04 and
                       abs(w["bottom"]-top)<3]
            require(len(matches)==1, f"Separate centred header for {text}: {matches}")
            return matches[0]
        b_headers = [word(label,b_x[lineage]+b_widths[lineage]/2,54.5)
                     for lineage,label in zip(GROUPS,ABBREVIATIONS,strict=True)]
        c_headers = [word(gep[3:],x+HEAT_WIDTH/2,54.5) for (lineage,gep),x in c_x.items()]
        for lineage,(x0,x1) in group_spans.items():
            parts = lineage.replace("_", " ").split()
            matches = [w for w in words if w["text"] in parts and abs(w["bottom"]-35)<3 and
                       x0-6 < w["x0"] < x1+6]
            require([w["text"] for w in matches] == parts and
                    abs((matches[0]["x0"]+matches[-1]["x1"])/2-(x0+x1)/2)<.04,
                    f"Centred group column title: {lineage}")
        b_header_gaps = [right["x0"]-left["x1"] for left,right in zip(b_headers,b_headers[1:])]
        epi_gap = c_headers[17]["x0"]-c_headers[16]["x1"]
        require(min(b_header_gaps) > 2 and epi_gap > 2, "Uncrowded adjacent column headings")
        # Every output vector cell is verified against the exact keyed geometry and colour.
        rendered_missing = Counter()
        dashes = [line for line in page.lines if line["stroking_color"] == DASH]
        for m in p.marks:
            x, y, width, height = (m[k] for k in ("x_pt","top_pt","width_pt","height_pt"))
            colour = tuple(m[k] for k in ("red", "green", "blue"))
            require(any(abs(r["x0"]-x)<.002 and abs(r["top"]-y)<.002 and abs(r["width"]-width)<.002 and
                        abs(r["height"]-height)<.002 and r["non_stroking_color"]==colour for r in page.rects),
                    f"Missing keyed PDF rectangle: {m}")
            if m["panel"] in {"b","c"}:
                dash_here = any(abs(line["x0"]-(x+width*.33))<.002 and abs(line["x1"]-(x+width*.67))<.002 and
                                abs(line["top"]-(y+height/2))<.002 for line in dashes)
                missing = score(m["value"]) is None
                require(dash_here == missing, f"Missing-value dash status in output PDF: {m}")
                if missing:
                    require(colour == NA_RGB, f"Missing-value fill in output PDF: {m}")
                    rendered_missing[m["panel"]] += 1
    qa.update(max_a_b_c_model_row_centre_difference_pt=max_row_error, heatmap_cell_width_pt=HEAT_WIDTH,
              heatmap_between_lineage_gap_pt=GROUP_GAP, independent_b_column_headers=len(b_headers),
              independent_c_programme_headers=len(c_headers), b_adjacent_header_gaps_pt=b_header_gaps,
              epithelial_10_14_header_gap_pt=epi_gap, pdf_font_character_counts={f"{f} {s} pt":n
              for (f,s),n in font_counts.items()}, actual_pdf_verified_vector_marks=vector_counts,
              actual_pdf_verified_NA_dashes=rendered_missing, no_text_overlaps_or_page_clipping=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--font-dir", type=Path, required=True)
    parser.add_argument("--pdftoppm", type=Path, required=True)
    args = parser.parse_args()
    base = args.baseline
    src = base/"Figure6/Source_Data"
    inputs = {
        "layout":base/"Figure6/Figure6_primary_rZ.pdf",
        "model_order":src/"Figure6_model_order_final.tsv",
        "composition":src/"Panel_a_recovered_cell_composition.tsv",
        "coverage":src/"Panel_b_primary_rZ_coverage.tsv",
        "old_c":src/"Panel_c_non_B_cell_frozen_rZ.tsv",
        "old_d":src/"Panel_d_B_cell_primary_rZ.tsv",
        "old_marks":base/"Figure6/QA/Figure6_plotted_data_marks.tsv",
        "main_samples":base/"Data/Primary_fixed_rZ_sample_scores.tsv.gz",
        "main_models":base/"Data/Primary_fixed_rZ_model_summary.tsv",
    }
    known = dict((n,h) for h,n in (line.split("  ",1) for line in (base/"SHA256SUMS.txt").read_text().splitlines()))
    for file in inputs.values():
        require(known[f"./{file.relative_to(base).as_posix()}"] == digest(file), f"Baseline checksum: {file}")
    args.output.mkdir(parents=True, exist_ok=False)
    p, qa = draw(inputs, args.font_dir, args.output)
    os_prefix = p.path.with_suffix("")
    for dpi, prefix in ((600, os_prefix), (120, args.output/"QA/Figure6_primary_rZ_abc_preview")):
        subprocess.run([str(args.pdftoppm),"-r",str(dpi),"-png","-singlefile",str(p.path),str(prefix)], check=True)
    with Image.open(p.path.with_suffix(".png")) as image:
        require(all(abs(v-600)<.1 for v in image.info["dpi"]), "600 dpi PNG")
        qa["PNG_dimensions_px"] = image.size
        qa["PNG_dpi"] = image.info["dpi"]
    qa["export_SHA256"] = {path.name:digest(path) for path in (p.path,p.path.with_suffix(".png"))}
    (args.output/"QA/Figure6_QA.json").write_text(json.dumps(qa,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in qa.items() if k not in {"input_SHA256","source_data_SHA256"}},indent=2))


if __name__ == "__main__":
    main()
