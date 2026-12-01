"""The RegNetAgents network-context block in TF/effector reports is readable text, not a raw dict dump."""
from orchestra_langgraph_workflow import OrchestraWorkflow

fmt = OrchestraWorkflow._format_network_context

_LONG = ("The protein encoded by this gene is part of a complex of proteins that constitute adherens junctions. "
         "AJs are necessary for the creation and maintenance of epithelial cell layers by regulating cell growth "
         "and adhesion between cells. The encoded protein also anchors the actin cytoskeleton and may be "
         "responsible for transmitting the contact inhibition signal that causes cells to stop dividing.")


def test_dict_is_formatted_not_dumped():
    ctx = {"gene": "CTNNB1", "ensembl_id": "ENSG00000168036", "cell_type": "epithelial_cell",
           "gene_info": {"gene_id": "CTNNB1", "gene_name": "CTNNB1", "function": _LONG}}
    text = "\n".join(fmt(ctx))
    assert "{" not in text and "'gene_info'" not in text
    assert "CTNNB1 | ENSG00000168036 | epithelial_cell" in text
    assert "Function:" in text


def test_long_function_is_cut_at_a_word_boundary():
    ctx = {"gene_info": {"gene_name": "X", "function": _LONG}}
    line = next(l for l in fmt(ctx) if l.startswith("- Function:"))
    assert line.endswith("...")
    assert len(line) <= 320


def test_extra_fields_summarised():
    ctx = {"gene": "G", "num_targets": 12, "targets": ["a", "b", "c"], "nested": {"x": 1, "y": 2}}
    text = "\n".join(fmt(ctx))
    assert "- num_targets: 12" in text
    assert "- targets: 3 items" in text
    assert "- nested: 2 fields" in text


def test_non_dict_falls_back_to_old_behaviour():
    assert fmt("plain text") == ["plain text"]
    assert fmt(["a", "b"]) == ["['a', 'b']"]
