"""Render the input and outputs of a standalone tutorial notebook."""
import json
import re
from pathlib import Path

from docutils import nodes
from sphinx.util.docutils import SphinxDirective


class NotebookCell(SphinxDirective):
    required_arguments = 1

    def run(self):
        _, filename = self.env.relfn2path(self.arguments[0])
        path = Path(filename)
        self.env.note_dependency(filename)
        book = json.loads(path.read_text(encoding="utf-8"))
        content = []
        for cell in book["cells"]:
            if cell["cell_type"] == "code":
                content.append(self.render_cell(cell))
            elif cell["cell_type"] == "markdown":
                source = "".join(cell["source"])
                if not source.startswith("# "):
                    content.extend(self.parse_text_to_nodes(source))
        return content

    def render_cell(self, cell):
        source = "".join(cell["source"])
        block = nodes.literal_block(source, source, language="python")
        number = cell["execution_count"]
        if number is None:
            number = " "
        prompt = nodes.paragraph(text=f"In [{number}]:", classes=["cell-prompt"])
        input_row = nodes.container("", prompt, block, classes=["notebook-row"])
        content = [input_row]
        for output in cell["outputs"]:
            kind = output["output_type"]
            label = f"Out[{number}]:" if kind == "execute_result" else ""
            prompt = nodes.paragraph(text=label, classes=["cell-prompt"])
            if kind == "stream":
                rendered = self.text_output("".join(output["text"]))
            elif kind == "error":
                rendered = self.text_output("\n".join(output["traceback"]))
            else:
                data = output["data"]
                if self.env.app.builder.format == "html" and "image/png" in data:
                    png = "".join(data["image/png"])
                    rendered = nodes.raw(
                        "", f'<img src="data:image/png;base64,{png}" alt="Plot of the tutorial calculation">',
                        format="html",
                    )
                elif self.env.app.builder.format == "html" and "text/html" in data:
                    rendered = nodes.raw("", "".join(data["text/html"]), format="html")
                else:
                    rendered = self.text_output("".join(data.get("text/plain", "")))
            output_body = nodes.container("", rendered, classes=["cell-output"])
            content.append(nodes.container("", prompt, output_body, classes=["notebook-row"]))
        return nodes.container("", *content, classes=["notebook-cell"])

    @staticmethod
    def text_output(text):
        text = re.sub(r"\x1b\[[0-?]*[ -/]*[@-~]", "", text)
        return nodes.literal_block(text, text, language="text")



def setup(app):
    app.add_directive("notebook-cell", NotebookCell)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
