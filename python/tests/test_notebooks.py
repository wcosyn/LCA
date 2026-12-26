"""The texts of the notebooks: formulas that VS Code shows as formulas."""
import glob
import json
import os
import re
import unittest

NOTEBOOKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "notebooks")


def glued_math(text):
    """The places where a $ has a letter or digit on the outer side (fm$^{-1}$, $^{12}$C). Jupyter accepts them, the Markdown of VS Code does not: it takes the text up to the next $ as the
    formula. Write $\\mathrm{fm}^{-1}$, $^{12}\\mathrm{C}$."""
    text = re.sub(r"```.*?```|`[^`]*`", lambda m: " " * len(m.group()), text, flags=re.S)
    text = re.sub(r"\$\$.*?\$\$", lambda m: " " * len(m.group()), text, flags=re.S)
    found = []
    for paragraph in re.split(r"\n\s*\n", text):
        dollars = [m.start() for m in re.finditer(r"(?<!\\)\$", paragraph)]
        if len(dollars) % 2:
            found.append("odd number of $: " + paragraph[:60])
        for first, last in zip(dollars[::2], dollars[1::2]):
            if re.match(r"\w", paragraph[first - 1:first]) or re.match(r"\w", paragraph[last + 1:last + 2]):
                found.append(paragraph[max(0, first - 10):last + 10])
    return found


class NotebookMath(unittest.TestCase):
    def test_rule(self):
        for text in ("2 fm$^{-1}$, then", "for $^{12}$C", "a $b", "x\n\n0p$_{3/2}$"):
            self.assertEqual(len(glued_math(text)), 1, text)
        for text in (r"2 $\mathrm{fm}^{-1}$, $^{12}\mathrm{C}$", "($k$)/$P$-", "`a$b` and `$HOME/x`", "is\n$$n = 1 .$$\nso", r"5 \$"):
            self.assertEqual(glued_math(text), [], text)

    def test_notebooks(self):
        files = sorted(glob.glob(os.path.join(NOTEBOOKS, "*.ipynb")))
        self.assertTrue(files or not os.path.isdir(NOTEBOOKS))
        for path in files:
            with open(path, encoding="utf-8") as f:
                cells = json.load(f)["cells"]
            for i, cell in enumerate(cells):
                if cell["cell_type"] == "markdown":
                    self.assertEqual(glued_math("".join(cell["source"])), [], "%s, cell %d" % (os.path.basename(path), i))


if __name__ == "__main__":
    unittest.main()
