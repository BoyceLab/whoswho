"""Regression checks for the December 2026 product 6 schema and older snapshots."""
import json

import pytest

from gene_spine.parsers import parse_orphadata_genes


def parse(tmp_path, gene):
    path = tmp_path / "en_product6.xml"
    path.write_text(f"""<DisorderList><Disorder><OrphaCode>123</OrphaCode>
        <Name>Example disorder</Name><DisorderGeneAssociationList>
        <DisorderGeneAssociation><Type><Name>Example link</Name></Type>
        <Gene>{gene}<OrphaNumber>999</OrphaNumber></Gene></DisorderGeneAssociation>
        </DisorderGeneAssociationList></Disorder></DisorderList>""")
    return parse_orphadata_genes("orphadata_genes", {}, path).iloc[0]


def test_product6_current(tmp_path):
    row = parse(tmp_path, """<Smb>EXAMPLE</Smb><GeneExternalReferenceSourceAssociationList>
        <GeneExternalReferenceSourceAssociation><Reference>12345</Reference>
        <ExternalReferenceSource><Source>HGNC</Source></ExternalReferenceSource>
        </GeneExternalReferenceSourceAssociation>
        <GeneExternalReferenceSourceAssociation><Reference>22222</Reference>
        <ExternalReferenceSource><Source>OMIM</Source></ExternalReferenceSource>
        </GeneExternalReferenceSourceAssociation></GeneExternalReferenceSourceAssociationList>""")
    assert row.symbol_in_source == "EXAMPLE"
    assert row.hgnc_id_in_source == "HGNC:12345"
    assert json.loads(row.extra) == {"orphacode": "123", "association_type": "Example link"}


def test_product6_legacy(tmp_path):
    row = parse(tmp_path, """<Symbol>EXAMPLE</Symbol><ExternalReferenceList>
        <ExternalReference><Source>HGNC</Source><Reference>HGNC:12345</Reference>
        </ExternalReference></ExternalReferenceList>""")
    assert row.symbol_in_source == "EXAMPLE"
    assert row.hgnc_id_in_source == "HGNC:12345"


def test_missing_identifiers_stop_build(tmp_path):
    with pytest.raises(ValueError, match="no readable gene identifiers"):
        parse(tmp_path, "<Name>Unknown</Name>")
