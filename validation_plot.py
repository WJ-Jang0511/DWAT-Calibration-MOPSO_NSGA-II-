"""Draw a self-contained SVG from the twenty Geum calibration compromises."""


def plot(pool, selected, dest):
    chosen = {(r["algorithm"], r["seed"]) for r in selected}
    navy, muted, blue, orange = "#12334b", "#49647a", "#0068ac", "#cf580d"
    seeds = sorted({r["seed"] for r in pool})
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 368" width="960" height="368" role="img">',
             '<title>Geum validation KGE by run, 2018–2022</title>',
             '<desc>Each point represents one calibration compromise. Outlines mark the two final choices.</desc>',
             '<rect width="960" height="368" fill="#ffffff"/>',
             '<g font-family="Arial, Helvetica, sans-serif">']

    def label(x, y, text, size=15, fill=navy, weight=400, anchor="start"):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{fill}" '
                     f'font-size="{size}" font-weight="{weight}">{text}</text>')

    def point(x, y, method, highlighted=False):
        if highlighted:
            parts.append(f'<circle cx="{x}" cy="{y}" r="10" fill="none" stroke="{navy}" stroke-width="2"/>')
        if method == "MOPSO":
            parts.append(f'<circle cx="{x}" cy="{y}" r="5.6" fill="{blue}"/>')
        else:
            parts.append(f'<rect x="{x-5}" y="{y-5}" width="10" height="10" fill="{orange}"/>')

    label(28, 34, "GEUM   /   2018–2022", 14, blue, 700)
    label(28, 66, "Validation KGE by run", 26, navy, 700)
    point(532, 56, "MOPSO")
    label(546, 61, "MOPSO", 15, navy, 600)
    point(640, 56, "NSGA-II")
    label(654, 61, "NSGA-II", 15, navy, 600)
    parts.append(f'<circle cx="759" cy="56" r="9" fill="white" stroke="{navy}" stroke-width="2"/>')
    label(776, 61, "Final selection", 15, navy, 600)

    def height(kge):
        return round(295 - (kge - 0.70) * 1000, 2)

    for tick in range(70, 91, 5):
        y = height(tick / 100)
        parts.append(f'<path d="M82 {y} H930" stroke="#d8e2ea" stroke-width="1"/>')
        label(68, y+5, f"{tick/100:.2f}", 15, muted, anchor="end")
    for i, seed in enumerate(seeds):
        center = 123 + i * 85
        label(center, 320, seed, 15, muted, anchor="middle")
        for r in pool:
            if r["seed"] != seed:
                continue
            method, kge = r["algorithm"], r["val_KGE"]
            x = center + (-9 if method == "MOPSO" else 9)
            parts.append(f'<g><title>{method}, seed {seed}, KGE {kge:.5f}</title>')
            point(x, height(kge), method, (method, seed) in chosen)
            parts.append("</g>")
    label(506, 350, "Random seed", 15, muted, 600, "middle")
    parts.append("</g></svg>")
    dest.write_text("\n".join(parts) + "\n", encoding="utf-8")
