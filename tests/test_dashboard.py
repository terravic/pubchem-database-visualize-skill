"""
Tests for UI Dashboard Generation & HTML Structure
Validates theme toggle, SVG iconography, 3D viewer hooks, safe script/HTML escaping,
single-pass placeholder substitution, sandboxed localStorage/clipboard handling,
fixed-width V2000 SDF parsing, and empty-state rendering without fabricated atoms.
"""

import json
from pathlib import Path
import re
import shutil
import subprocess

import pytest

from run_pipeline import generate_dashboard_html


def _sample_profile() -> dict:
    return {
        "cid": 2244,
        "identifiers": {
            "iupac_name": "2-acetyloxybenzoic acid",
            "canonical_smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "isomeric_smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "molecular_formula": "C9H8O4",
            "inchi": "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
            "inchi_key": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            "query_input": "aspirin",
        },
        "properties": {
            "molecular_weight": 180.16,
            "xlogp": 1.2,
            "h_bond_donors": 1,
            "h_bond_acceptors": 4,
            "tpsa": 63.6,
            "rotatable_bonds": 2,
            "heavy_atoms": 13,
            "exact_mass": 180.042,
            "complexity": 212.0,
        },
        "drug_likeness": {
            "lipinski_rule_of_five": {
                "compliant": True,
                "violations": 0,
                "violation_details": [],
                "status": "COMPLIANT",
            },
            "veber_rule": {
                "compliant": True,
                "violations": 0,
                "violation_details": [],
                "status": "COMPLIANT",
            },
        },
        "safety": {
            "signal_word": "WARNING",
            "hazard_statements": [{"code": "H302", "statement": "Harmful if swallowed"}],
            "precautionary_statements": [],
            "pictograms": ["GHS07-harmful"],
        },
        "pharmacology": {
            "indications": "Test indications",
            "mechanism_of_action": "Test MoA",
            "targets": ["COX-1"],
        },
        "bioassays": {
            "total_tested": 100,
            "total_active": 5,
            "active_assays": [],
        },
        "analogs": [],
        "has_3d_conformer": True,
    }


def test_dashboard_html_generation(tmp_path: Path):
    sample_profile = _sample_profile()
    sample_sdf = "2244\n -Test-\n$$$$\n"
    out_html = tmp_path / "test_dashboard.html"

    generate_dashboard_html(sample_profile, sample_sdf, out_html)

    assert out_html.is_file()
    content = out_html.read_text(encoding="utf-8")

    # Verify structural HTML tags & offline self-containment (no external font CDN)
    assert "<!DOCTYPE html>" in content
    assert "<html" in content
    assert "</html>" in content
    assert "fonts.googleapis.com" not in content
    assert "fonts.gstatic.com" not in content

    # Verify essential DOM component IDs and view titles
    assert "3D Molecular View" in content
    assert 'id="molviewer"' in content
    assert 'id="canvas-3d"' in content
    assert 'id="viewer-empty-state"' in content
    assert 'id="physics-canvas"' not in content
    assert 'id="radar-svg"' in content
    assert 'id="properties-list"' in content
    assert 'id="hazard-statements"' in content

    # Verify Light / Dark theme toggle button and clean SVG icons
    assert 'id="theme-toggle-btn"' in content
    assert "sun-icon" in content
    assert "moon-icon" in content

    # Verify Unified 3D Viewer Toolbar controls and Inspector
    assert 'id="btn-ballstick"' in content
    assert 'id="btn-stick"' in content
    assert 'id="btn-sphere"' in content
    assert 'id="btn-wireframe"' in content
    assert 'id="btn-label-toggle"' in content
    assert 'id="btn-measure"' in content
    assert 'id="btn-spin"' in content
    assert 'id="atom-tooltip"' in content
    assert 'id="viewer-hud"' in content

    # Verify copy buttons use data-copy-key instead of injectable inline onclick
    assert "copy-btn" in content
    assert 'data-copy-key="smiles"' in content
    assert 'onclick="copyText(' not in content

    # Verify native zero-dependency visualization engines
    assert "class Molecule3DViewer" in content
    assert "class Static3DStructureViewer" in content

    # Verify data payloads were injected and placeholders replaced
    assert "/* __COMPOUND_DATA_PLACEHOLDER__ */ null" not in content
    assert "/* __CONFORMER_SDF_PLACEHOLDER__ */ null" not in content
    assert "2-acetyloxybenzoic acid" in content
    assert "BSYNRYMUTXBXSQ-UHFFFAOYSA-N" in content


def test_dashboard_script_escaping_and_single_pass_placeholder(tmp_path: Path):
    profile = _sample_profile()
    profile["identifiers"]["iupac_name"] = "</script><script>alert(1)</script>"
    profile["identifiers"]["canonical_smiles"] = "C/C=C\\C"
    profile["pharmacology"]["indications"] = "Literal /* __CONFORMER_SDF_PLACEHOLDER__ */ null marker & \u2028\u2029"

    out_html = tmp_path / "xss_dashboard.html"
    generate_dashboard_html(profile, "2244\n  -OEChem-09152621003D\n$$$$\n", out_html)
    content = out_html.read_text(encoding="utf-8")

    # Only the single closing </script> tag at the end of the script block may exist
    assert content.count("</script>") == 1
    assert "</script><script>" not in content
    assert "\\u003c/script\\u003e\\u003cscript\\u003ealert(1)\\u003c/script\\u003e" in content
    assert "\\u2028" in content
    assert "\\u2029" in content

    # Single-pass replacement must NOT corrupt the placeholder string embedded inside DATA
    data_match = re.search(r"const DATA = (\{.*?\});\n", content)
    assert data_match is not None
    parsed_data = json.loads(data_match.group(1))
    assert parsed_data["pharmacology"]["indications"] == profile["pharmacology"]["indications"]
    assert parsed_data["identifiers"]["canonical_smiles"] == "C/C=C\\C"


@pytest.mark.skipif(shutil.which("node") is None, reason="node runtime not installed")
def test_dashboard_js_runtime_sandbox_v2000_and_empty_state(tmp_path: Path):
    profile = _sample_profile()
    profile["identifiers"]["canonical_smiles"] = "C/C=C\\C'\"<img src=x onerror=1>"
    # Omit molecular_weight/xlogp/tpsa to verify undefined guards do not crash init()
    profile["properties"] = {
        "h_bond_donors": 0,
        "h_bond_acceptors": 0,
        "rotatable_bonds": 0,
        "heavy_atoms": 2,
    }
    profile["safety"]["hazard_statements"] = [{"code": "H302<x>", "statement": "<script>x</script>"}]

    # V2000 SDF with abutted negative coordinates (no space between X and Y)
    abutted_sdf = (
        "9999\n"
        "  -OEChem-09152621003D\n"
        "\n"
        "  2  1  0     0  0  0  0  0  0999 V2000\n"
        " -100.1234-100.5678    0.1234 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.0000    2.0000    3.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0  0  0  0\n"
        "M  END\n"
        "$$$$\n"
    )

    out_html = tmp_path / "runtime_test.html"
    generate_dashboard_html(profile, abutted_sdf, out_html)
    html_text = out_html.read_text(encoding="utf-8")
    script_match = re.search(r"<script>\n(.*?)\n  </script>", html_text, re.DOTALL)
    assert script_match is not None

    node_harness = """
const vm = require('vm');
const fs = require('fs');
const code = fs.readFileSync(process.argv[2], 'utf8');

function makeEl(id) {
  const listeners = {};
  return {
    id,
    textContent: '',
    innerHTML: '',
    className: '',
    hidden: false,
    dataset: {},
    style: {},
    parentElement: null,
    offsetWidth: 600,
    offsetHeight: 410,
    classList: {
      _set: new Set(),
      add(c) { this._set.add(c); },
      remove(c) { this._set.delete(c); },
      contains(c) { return this._set.has(c); },
      toggle(c, f) { f === undefined ? (this._set.has(c) ? this._set.delete(c) : this._set.add(c)) : (f ? this._set.add(c) : this._set.delete(c)); },
    },
    getBoundingClientRect() { return { width: 600, height: 410, left: 0, top: 0 }; },
    getContext() {
      return {
        setTransform() {}, clearRect() {}, save() {}, restore() {},
        beginPath() {}, arc() {}, fill() {}, stroke() {}, moveTo() {},
        lineTo() {}, setLineDash() {}, fillText() {}, roundRect() {},
        measureText() { return { width: 20 }; },
      };
    },
    addEventListener(ev, fn) { (listeners[ev] = listeners[ev] || []).push(fn); },
    querySelectorAll() { return []; },
  };
}

const els = {};
let domLoadedCb = null;
const sandbox = {
  console,
  Math,
  Number,
  String,
  Array,
  Object,
  Set,
  parseInt,
  parseFloat,
  setTimeout: () => 0,
  requestAnimationFrame: () => 0,
  cancelAnimationFrame: () => 0,
  localStorage: {
    getItem() { throw new Error('SecurityError'); },
    setItem() { throw new Error('SecurityError'); },
  },
  navigator: {},
  document: {
    body: Object.assign(makeEl('body'), {
      appendChild() {},
      removeChild() {},
    }),
    getElementById(id) { return els[id] || (els[id] = makeEl(id)); },
    querySelectorAll() { return []; },
    createElement() { return Object.assign(makeEl('tmp'), { setAttribute() {}, select() {} }); },
    execCommand() { return false; },
  },
  window: null,
};
sandbox.window = sandbox;
sandbox.window.addEventListener = (ev, fn) => { if (ev === 'DOMContentLoaded') domLoadedCb = fn; };
sandbox.window.devicePixelRatio = 1;

vm.runInNewContext(code, sandbox);
domLoadedCb();

const v = sandbox.window.viewer3d;
if (v.atoms.length !== 2) throw new Error('Expected 2 atoms, got ' + v.atoms.length);
if (Math.abs(v.atoms[0].origX - (-100.1234)) > 1e-4) throw new Error('Bad X: ' + v.atoms[0].origX);
if (Math.abs(v.atoms[0].origY - (-100.5678)) > 1e-4) throw new Error('Bad Y: ' + v.atoms[0].origY);
if (Math.abs(v.atoms[0].origZ - 0.1234) > 1e-4) throw new Error('Bad Z: ' + v.atoms[0].origZ);
if (v.atoms[0].symbol !== 'C') throw new Error('Bad sym: ' + v.atoms[0].symbol);
if (els['hazard-statements'].innerHTML.includes('<script>')) throw new Error('Unescaped hazard HTML');
if (els['properties-list'].innerHTML.includes('<img')) throw new Error('Unescaped SMILES HTML');

// Verify null SDF does NOT fabricate fake atoms and unhides empty state
v.parseSDF(null);
if (v.atoms.length !== 0) throw new Error('Fabricated atoms for null SDF: ' + v.atoms.length);
if (els['viewer-empty-state'].hidden !== false) throw new Error('Empty state should be visible');

// Verify copyText does not throw when navigator.clipboard is missing
sandbox.copyText(makeEl('btn'), 'C/C=C\\\\C');
"""
    script_file = tmp_path / "extracted.js"
    script_file.write_text(script_match.group(1), encoding="utf-8")
    harness_file = tmp_path / "harness.js"
    harness_file.write_text(node_harness, encoding="utf-8")

    proc = subprocess.run(
        ["node", str(harness_file), str(script_file)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Node harness failed:\nstdout={proc.stdout}\nstderr={proc.stderr}"
