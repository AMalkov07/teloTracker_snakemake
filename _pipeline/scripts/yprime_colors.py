"""One colour per Y' group, shared by every figure that draws Y' IDs (the day-0 Y' map,
the onion-skin / Y'-copy plots, the per-read structure plot), so ID2 is the same red
everywhere.

cluster_yprimes_paper_method.py names each group after its number: ID1 Gray, ID2 Red,
ID3 Green, ... (ID_COLOR_NAMES, wrapping after 20), and writes the name into the Y'
library headers (...#Long/Tandem/ID2_Red). The colour of a group is that name looked up
in COLOR_HEX. A library with its own names (curated RepeatMasker libraries:
ID2_Red-Light) keeps them; a name that is unknown, or a colour a lower-numbered group
already has (ID21 wraps back to Gray), takes the next SPARE colour.

Without a library the same scheme is applied to the ID number alone, which gives the
same colours as a pipeline-made library.
"""
import re

# The order cluster_yprimes_paper_method.py hands the names out in: ID1 = Gray, ID2 = Red, ...
ID_COLOR_NAMES = [
    'Gray', 'Red', 'Green', 'Orange', 'Purple',
    'Blue', 'Yellow', 'Cyan', 'Magenta', 'Brown',
    'Pink', 'Teal', 'Olive', 'Navy', 'Coral',
    'Lavender', 'Maroon', 'Gold', 'Lime', 'Slate',
]
COLOR_HEX = {
    "Gray": "#8a8d8f", "Grey": "#8a8d8f", "Red": "#e34948", "Green": "#1a9e4a",
    "Orange": "#f07f14", "Purple": "#6a4bbf", "Blue": "#2a78d6", "Yellow": "#e0a500",
    "Cyan": "#00b3c0", "Magenta": "#c13d96", "Brown": "#8a5a44", "Pink": "#f19a9a",
    "Teal": "#2f8f8a", "Olive": "#8f9a2c", "Navy": "#26407a", "Coral": "#ff7f61",
    "Lavender": "#b9a2e0", "Maroon": "#8e1f2a", "Gold": "#c9a227", "Lime": "#9ed84a",
    "Slate": "#5f6f82",
}
SPARE = ["#b15928", "#6a3d9a", "#33a02c", "#1f78b4", "#e7298a", "#a6761d", "#1b9e77",
         "#d95f02", "#7570b3", "#66a61e"]
LAST_RESORT = "#999999"     # a group past the spares
NOT_AN_ID = "#ffffff"       # a copy with no group (unresolved day-0 copy, '?')
INK = "#0b0b0b"

_ID_RE = re.compile(r"ID(\d+)(?:_([A-Za-z]+)(?:-([A-Za-z]+))?)?")
_SHADE_TAG = {"Light": "L", "Dark": "D", "Neutral": "N"}


def shade(hex_color, which):
    """Lighter ('Light') or darker ('Dark') version of a colour; anything else unchanged."""
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    if which == "Light":
        r, g, b = (int(c + (255 - c) * 0.40) for c in (r, g, b))
    elif which == "Dark":
        r, g, b = (int(c * 0.65) for c in (r, g, b))
    return f"#{r:02x}{g:02x}{b:02x}"


def label_ink(hex_color):
    """Black or white text, whichever reads better on this fill."""
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    return INK if 0.299 * r + 0.587 * g + 0.114 * b > 150 else "white"


def group_key(gid):
    """Sort key for group ids '2', '2L', '10', '?'."""
    m = re.match(r"(\d+)([A-Z]?)", gid)
    return (gid == "?", int(m.group(1)) if m else 0, m.group(2) if m else "")


def assign_colors(color_names, taken=()):
    """{group id: colour name ('Red', 'Red-Light')} -> {group id: hex}. Groups are taken in
    number order; an unknown name, or a colour already taken (here or in `taken`), gets the
    next free spare."""
    colors, taken = {}, set(taken)
    for gid in sorted(color_names, key=group_key):
        base, _, shd = color_names[gid].partition("-")
        hexc = COLOR_HEX.get(base)
        hexc = shade(hexc, shd) if (hexc and shd) else hexc
        if hexc is None or hexc in taken:
            hexc = next((c for c in SPARE if c not in taken), LAST_RESORT)
        colors[gid] = hexc
        taken.add(hexc)
    return colors


def library_color_names(fasta, variant=False):
    """{group id: colour name} from a Y' library's headers (first header of a group wins).
    variant=True keeps the shade as its own group: '2L' -> 'Red-Light'."""
    names = {}
    for line in open(fasta):
        if not line.startswith(">"):
            continue
        ann = line[1:].strip().split("#", 1)[1] if "#" in line else ""
        m = _ID_RE.search(ann)
        if not m or not m.group(2):
            continue
        gid, cname, shd = m.group(1), m.group(2), m.group(3) or ""
        if variant and shd:
            gid += _SHADE_TAG.get(shd, shd[0])
            cname += "-" + shd
        names.setdefault(gid, cname)
    return names


def default_color_names(max_id):
    """The names cluster_yprimes_paper_method.py would give groups 1..max_id."""
    return {str(n): ID_COLOR_NAMES[(n - 1) % len(ID_COLOR_NAMES)] for n in range(1, max_id + 1)}


class YPrimeColors:
    """Callable: Y' ID as the pipeline writes it ('ID2', 'ID2_Red-Light', '2', '2L') -> hex.

    fasta: the day-0 Y' library (extracted_yprimes_<strain>.fasta); None = the default scheme.
    variant: keep curated shade variants apart (ID2_Red-Light lighter than ID2_Red-Dark).
    """

    def __init__(self, fasta=None, variant=False):
        self.variant = variant
        lib = library_color_names(fasta, variant) if fasta else {}
        self.colors = assign_colors(lib)
        # numbers the library does not have still get their default colour, after the
        # library's own groups and without taking any colour they use
        in_lib = {re.match(r"\d+", g).group() for g in lib}
        top = max([int(n) for n in in_lib] + [30])
        extra = {g: c for g, c in default_color_names(top).items() if g not in in_lib}
        self.colors.update(assign_colors(extra, taken=self.colors.values()))

    def gid(self, name):
        """'ID2_Red-Light' -> '2L' (variant) or '2'; None when the name is not a Y' ID."""
        name = str(name)
        m = re.fullmatch(r"(\d+)([A-Z]?)", name)
        if m:
            return name if self.variant else m.group(1)
        m = _ID_RE.fullmatch(name)
        if not m:
            return None
        gid = m.group(1)
        if self.variant and m.group(3):
            gid += _SHADE_TAG.get(m.group(3), m.group(3)[0])
        return gid

    def __call__(self, name):
        gid = self.gid(name)
        if gid is None:
            return NOT_AN_ID
        if gid in self.colors:
            return self.colors[gid]
        base = re.match(r"\d+", gid).group()      # a shade the library does not have
        return self.colors.get(base, LAST_RESORT)


def id_sort_key(name):
    """Natural order for legend entries: ID2 before ID10, non-IDs last."""
    m = re.match(r"ID(\d+)", str(name))
    return (0, int(m.group(1)), str(name)) if m else (1, 0, str(name))
