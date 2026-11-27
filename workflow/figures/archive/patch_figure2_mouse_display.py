"""Split the Mouse Figure 2 legend using only two local content-stream edits."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from PIL import Image, ImageChops, ImageDraw
from pypdf import PdfReader, PdfWriter


BASE_SHA256 = "2319f82ac702ce23f90520586104b2965fd34869b13a3696c430eec53ae21e88"
BASE_PNG_SHA256 = "a0147fa21b012f9791bcf97fe5aa2a67f406e7ba62fb89544fe9f8ee1e24552b"
DPI = 300
SIZE = (1008.0, 756.0)
GRAY = (208, 208, 208)
OLD_TEXT = b"11 0 0 11 753.478 485.4473 Tm\n(Unresolved)Tj\nET\n"
BLOCK_HEADER = b"q\n0 756 1008 -756 re\nW n\n0.816 g\nq 1 0 0 1 743.2275 485.8804 cm\n"
RIGHT_SPARE_ENTRY = b"q 1 0 0 1 895.4902 471.4512 cm"
MAJOR_LABEL_BOXES_PT = {
    "renamed_Unassigned": (752.5, 261.5, 819.0, 275.0),
    "inserted_Other_endothelial": (891.0, 276.0, 1000.0, 290.0),
}


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def point_to_pixels(x, y, *, top=False):
    scale = DPI / 72
    return int(x * scale + top * .99999), int(y * scale + top * .99999)


def patch_content(source):
    assert source.count(OLD_TEXT) == 1
    assert source.count(BLOCK_HEADER) == 1
    assert source.count(RIGHT_SPARE_ENTRY) == 0
    block_start = source.index(BLOCK_HEADER)
    block_end = source.index(OLD_TEXT) + len(OLD_TEXT)
    block = source[block_start:block_end]
    assert block.count(b"743.2275 485.8804 cm") == 2
    assert block.count(b"0.816 G") == 1 and block.count(b"0.816 g") == 1
    # Same vertical position as Mouse legend's existing last line in the left column.
    assert source.count(b"743.2275 471.4512 cm") == 2
    assert source.count(b"753.478 471.0176 Tm") == 1
    assert source.count(b"905.7402 485.4473 Tm") == 1

    extra = block.replace(b"743.2275 485.8804 cm", b"895.4902 471.4512 cm")
    extra = extra.replace(b"753.478 485.4473 Tm", b"905.7402 471.0176 Tm")
    extra = extra.replace(b"(Unresolved)Tj", b"(Other endothelial)Tj")
    modified = source.replace(OLD_TEXT, OLD_TEXT.replace(b"Unresolved", b"Unassigned"))
    assert modified.endswith(b"EMC \n")
    updated = modified[:-5] + extra + modified[-5:]
    assert updated.count(b"(Other endothelial)Tj") == 2
    assert updated.count(RIGHT_SPARE_ENTRY) == 2
    return updated


def pin_arial(page):
    font = page["/Resources"]["/Font"]["/TT0"]
    assert font["/BaseFont"].endswith("ArialMT")
    first, last = int(font["/FirstChar"]), int(font["/LastChar"])
    widths = font["/Widths"]
    for char in set("UnassignedOther endothelial"):
        assert first <= ord(char) <= last and widths[ord(char) - first] > 0
    new_label_width_pt = 11 / 1000 * sum(widths[ord(ch) - first] for ch in "Other endothelial")
    assert 905.7402 + new_label_width_pt < SIZE[0] - 8
    return new_label_width_pt


def render(pdf, png, renderer):
    subprocess.run(
        [str(renderer), "-png", "-singlefile", "-r", str(DPI), str(pdf), str(png.with_suffix(""))],
        check=True,
    )


def mask_diff(before, after):
    with Image.open(before) as baseline, Image.open(after) as candidate:
        assert baseline.mode == candidate.mode == "RGB"
        assert baseline.size == candidate.size == (4200, 3150)
        regions = {}
        for name, (x0, y0, x1, y1) in MAJOR_LABEL_BOXES_PT.items():
            regions[name] = (*point_to_pixels(x0, y0), *point_to_pixels(x1, y1, top=True))
        new_box = next(region for name, region in regions.items() if name.startswith("inserted"))
        assert baseline.crop(new_box).getextrema() == ((255,255),) * 3
        red, green, blue = ImageChops.difference(baseline, candidate).split()
        delta = ImageChops.lighter(red, ImageChops.lighter(green, blue))
        mask = Image.new("L", delta.size)
        draw = ImageDraw.Draw(mask)
        for region in regions.values():
            draw.rectangle(region, fill=255)
        exterior = ImageChops.multiply(delta, ImageChops.invert(mask))
        assert exterior.getbbox() is None
        counts = {name: sum(delta.crop(region).histogram()[1:]) for name, region in regions.items()}
        assert all(counts.values())
        old_swatch = point_to_pixels(743.2275, 756 - (485.8804 + 2.5))
        human_swatch = point_to_pixels(368.5708, 756 - (500.3091 + 2.5))
        new_swatch = point_to_pixels(895.4902, 756 - (471.4512 + 2.5))
        assert baseline.getpixel(old_swatch) == candidate.getpixel(old_swatch) == GRAY
        assert baseline.getpixel(human_swatch) == candidate.getpixel(human_swatch) == GRAY
        assert candidate.getpixel(new_swatch) == GRAY
    return {
        "permitted_pixel_windows": regions,
        "changed_pixels_by_legend_entry": counts,
        "changed_pixels_outside_legend_windows": 0,
        "new_row_before_completely_white": True,
        "mouse_swatch_centres_rgb": [GRAY, GRAY],
        "human_Other_endothelial_swatch_centre_rgb": GRAY,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-pdf", required=True, type=Path)
    parser.add_argument("--base-png", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--pdftoppm", required=True, type=Path)
    args = parser.parse_args()

    assert sha256(args.base_pdf) == BASE_SHA256 and sha256(args.base_png) == BASE_PNG_SHA256
    before = PdfReader(args.base_pdf)
    base = before.pages[0]
    assert len(before.pages) == 1 and base.rotation == 0
    assert tuple(float(x) for x in (base.mediabox.width, base.mediabox.height)) == SIZE
    text_before = base.extract_text().rstrip()
    assert text_before.count("Unresolved") == text_before.count("Other endothelial") == 1
    assert text_before.count("Unassigned") == 0 and text_before.endswith("Lymphatic")
    new_width = float(pin_arial(base))
    raw = base["/Contents"].get_data()
    patched = patch_content(raw)

    args.out_dir.mkdir(exist_ok=True)
    pdf = args.out_dir / "Figure2_V2_final.pdf"
    png = args.out_dir / "Figure2_V2_final.png"
    qa = args.out_dir / "Figure2_mouse_display_split_QA.json"
    for path in [pdf, png, qa]:
        if path.exists():
            raise FileExistsError(path)
    writer = PdfWriter(clone_from=before)
    writer.pages[0]["/Contents"].set_data(patched)
    writer.write(pdf)
    after = PdfReader(pdf).pages[0]
    assert after.mediabox == base.mediabox and after.cropbox == base.cropbox
    assert after["/Contents"].get_data() == patched
    text_after = after.extract_text().rstrip()
    assert text_after == text_before.replace("Unresolved", "Unassigned") + "\nOther endothelial"
    assert text_after.count("Naïve/IgD B") == 2
    original_images, updated_images = [
        p["/Resources"]["/XObject"] for p in (base, after)
    ]
    assert set(original_images) == set(updated_images) == {"/Im0","/Im1","/Im2","/Im3"}
    for key in original_images:
        assert original_images[key]._data == updated_images[key]._data
        assert original_images[key].get_data() == updated_images[key].get_data()

    render(pdf, png, args.pdftoppm)
    difference_report = mask_diff(args.base_png, png)
    summary = {
        "source_pdf": args.base_pdf.name,
        "source_pdf_sha256": BASE_SHA256,
        "source_png": args.base_png.name,
        "source_png_sha256": BASE_PNG_SHA256,
        "output_pdf_sha256": sha256(pdf),
        "output_png_sha256": sha256(png),
        "legend_edits": ["Unresolved to Unassigned", "new Other endothelial legend item"],
        "new_item_font": "original ArialMT regular 11 pt",
        "new_item_x_left_pt": 905.7402,
        "new_item_width_pt": new_width,
        "new_item_x_right_pt": 905.7402 + new_width,
        "new_item_row_matches_Activated_CD4_T_vertical_position": True,
        "figure_other_extracted_text_identical": True,
        "compressed_and_decoded_UMAP_image_streams_identical": sorted(original_images),
        "output_dpi": DPI,
        "raster_qa": difference_report,
    }
    with qa.open("x", encoding="utf-8") as file:
        json.dump(summary, file, ensure_ascii=False, indent=2)
        file.write("\n")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
