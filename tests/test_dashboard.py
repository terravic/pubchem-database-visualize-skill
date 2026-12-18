"""
Tests for UI Dashboard Generation & HTML Structure
Validates theme toggle, SVG iconography, 3D viewer hooks, safe script/HTML escaping,
single-pass placeholder substitution, sandboxed localStorage/clipboard handling,
fixed-width V2000 SDF parsing, and empty-state rendering without fabricated atoms.
"""

from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess

import pytest

from run_pipeline import generate_dashboard_html


class _DashboardHTMLInspector(HTMLParser):
    """Stdlib HTML parser extracting <style>, <script>, and #themeSelector buttons."""

    def __init__(self) -> None:
        super().__init__()
        self.styles: list[str] = []
        self.scripts: list[str] = []
        self.theme_buttons: list[dict] = []
        self._capture_tag: str | None = None
        self._capture_buf: list[str] = []
        self._in_theme_selector = False
        self._theme_selector_depth = 0
        self._cur_btn: dict | None = None
        self._svg_depth = 0

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attr_map = dict(attrs)
        if tag in ("style", "script"):
            self._capture_tag = tag
            self._capture_buf = []
            return
        if tag == "div" and attr_map.get("id") == "themeSelector":
            self._in_theme_selector = True
            self._theme_selector_depth = 1
            return
        if self._in_theme_selector:
            if tag == "div":
                self._theme_selector_depth += 1
            elif tag == "button":
                self._cur_btn = {"attrs": attr_map, "has_svg": False, "visible_text": []}
            elif self._cur_btn is not None and tag == "svg":
                self._cur_btn["has_svg"] = True
                self._svg_depth += 1

    def handle_endtag(self, tag: str) -> None:
        if tag == self._capture_tag:
            text = "".join(self._capture_buf)
            if tag == "style":
                self.styles.append(text)
            else:
                self.scripts.append(text)
            self._capture_tag = None
            self._capture_buf = []
            return
        if not self._in_theme_selector:
            return
        if tag == "div":
            self._theme_selector_depth -= 1
            if self._theme_selector_depth == 0:
                self._in_theme_selector = False
        elif tag == "svg" and self._svg_depth > 0:
            self._svg_depth -= 1
        elif tag == "button" and self._cur_btn is not None:
            self._cur_btn["visible_text"] = "".join(self._cur_btn["visible_text"]).strip()
            self.theme_buttons.append(self._cur_btn)
            self._cur_btn = None

    def handle_data(self, data: str) -> None:
        if self._capture_tag is not None:
            self._capture_buf.append(data)
        elif self._cur_btn is not None and self._svg_depth == 0:
            self._cur_btn["visible_text"].append(data)


def _inspect_html(html_text: str) -> _DashboardHTMLInspector:
    inspector = _DashboardHTMLInspector()
    inspector.feed(html_text)
    inspector.close()
    return inspector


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

    # Verify icon-only 3-way Light / Dark / System theme selector (zero visible text)
    assert 'id="theme-toggle-btn"' not in content
    assert 'onclick="toggleTheme()' not in content
    assert 'id="themeSelector"' in content
    assert 'role="group"' in content
    assert 'id="themeBtnLight"' in content
    assert 'id="themeBtnDark"' in content
    assert 'id="themeBtnSystem"' in content

    parsed = _inspect_html(content)
    assert len(parsed.theme_buttons) == 3
    for btn in parsed.theme_buttons:
        assert "onclick" not in btn["attrs"]
        assert btn["has_svg"] is True
        assert btn["visible_text"] == "", (
            f"Theme button must contain zero visible text, got: {btn['visible_text']!r}"
        )

    # Verify CSS does not use bare [data-theme=...] that would match theme buttons
    assert len(parsed.styles) == 1
    for match in re.finditer(r"([^\s{},]+)?\[data-theme=", parsed.styles[0]):
        prefix = match.group(1) or ""
        assert prefix in (":root", "html"), f"Unscoped [data-theme=] selector in CSS: {match.group(0)!r}"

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

    # Only the anti-FOUC <head> script and the main dashboard script closing tags may exist
    assert content.count("</script>") == 2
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
        "xlogp": "not-a-number",
        "h_bond_donors": 0,
        "h_bond_acceptors": 0,
        "rotatable_bonds": 0,
        "heavy_atoms": 2,
    }
    profile["safety"]["hazard_statements"] = [{"code": "H302<x>", "statement": "<script>x</script>"}]
    profile["bioassays"]["active_assays"] = [
        {"aid": 42, "name": "SameName Assay", "target": "SameName Assay", "activity": "Active"}
    ]
    profile["analogs"] = [
        {"cid": 123, "iupac_name": "test-analog", "molecular_formula": "CH4", "similarity_score": "invalid"}
    ]
    del profile["drug_likeness"]

    # V2000 SDF with abutted negative coordinates, unknown element (Na), uppercase halogen (CL),
    # a malformed atom line (atom 3), and a self-bond (1-1)
    abutted_sdf = (
        "9999\n"
        "  -OEChem-09152621003D\n"
        "\n"
        "  4  3  0     0  0  0  0  0  0999 V2000\n"
        " -100.1234-100.5678    0.1234 Na  0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.0000    2.0000    3.0000 CL  0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   bad_num   bad_num   bad_num O   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.0000    3.0000    4.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0  0  0  0\n"
        "  1  1  1  0  0  0  0\n"
        "  2  4  1  0  0  0  0\n"
        "M  END\n"
        "$$$$\n"
    )

    out_html = tmp_path / "runtime_test.html"
    generate_dashboard_html(profile, abutted_sdf, out_html)
    html_text = out_html.read_text(encoding="utf-8")
    parsed = _inspect_html(html_text)
    assert len(parsed.scripts) == 2
    fouc_code, main_code = parsed.scripts

    node_harness = """
const assert = require('assert').strict;
const vm = require('vm');
const fs = require('fs');
const foucCode = fs.readFileSync(process.argv[2], 'utf8');
const mainCode = fs.readFileSync(process.argv[3], 'utf8');

function makeEl(id, extra = {}) {
  const listeners = {};
  const attrs = {};
  return Object.assign({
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
      toggle(c, force) {
        const shouldAdd = force === undefined ? !this._set.has(c) : Boolean(force);
        if (shouldAdd) this._set.add(c);
        else this._set.delete(c);
      },
    },
    setAttribute(k, v) { attrs[k] = String(v); },
    getAttribute(k) { return Object.prototype.hasOwnProperty.call(attrs, k) ? attrs[k] : null; },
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
    removeEventListener() {},
    dispatch(ev) { (listeners[ev] || []).forEach((fn) => fn({ target: this })); },
    querySelectorAll() { return []; },
  }, extra);
}

const els = {};
const themeButtons = [
  makeEl('themeBtnLight', { dataset: { theme: 'light' } }),
  makeEl('themeBtnDark', { dataset: { theme: 'dark' } }),
  makeEl('themeBtnSystem', { dataset: { theme: 'system' } }),
];
themeButtons.forEach((b) => { els[b.id] = b; });
els['themeSelector'] = makeEl('themeSelector', { querySelectorAll() { return themeButtons; } });

let systemDark = true;
const mqlListeners = [];
const mql = {
  get matches() { return systemDark; },
  addEventListener(ev, fn) { if (ev === 'change') mqlListeners.push(fn); },
};

let domLoadedCb = null;
const docEl = makeEl('html');
const sandbox = {
  console,
  Math,
  Number,
  String,
  Array,
  Object,
  Set,
  Boolean,
  parseInt,
  parseFloat,
  setTimeout: () => 0,
  clearTimeout: () => 0,
  requestAnimationFrame: () => 0,
  cancelAnimationFrame: () => 0,
  localStorage: {
    getItem() { throw new Error('SecurityError'); },
    setItem() { throw new Error('SecurityError'); },
  },
  matchMedia(query) {
    if (query === '(prefers-color-scheme: dark)') return mql;
    return { matches: false, addEventListener() {} };
  },
  navigator: {},
  document: {
    documentElement: docEl,
    body: Object.assign(makeEl('body'), {
      appendChild() {},
      removeChild() {},
    }),
    getElementById(id) { return els[id] || (els[id] = makeEl(id)); },
    querySelectorAll(sel) {
      if (sel.includes('themeSelector')) return themeButtons;
      return [];
    },
    createElement() { return Object.assign(makeEl('tmp'), { select() {} }); },
    execCommand() { return false; },
  },
  window: null,
};
sandbox.window = sandbox;
sandbox.window.addEventListener = (ev, fn) => { if (ev === 'DOMContentLoaded') domLoadedCb = fn; };
sandbox.window.removeEventListener = () => {};
sandbox.window.devicePixelRatio = 1;

// Run anti-FOUC head script before DOMContentLoaded
vm.runInNewContext(foucCode, sandbox);
assert.equal(docEl.getAttribute('data-theme'), 'dark');

vm.runInNewContext(mainCode, sandbox);
domLoadedCb();

// Default mode is system, following systemDark=true -> dark
assert.equal(themeButtons[2].getAttribute('aria-pressed'), 'true');
assert.equal(themeButtons[0].getAttribute('aria-pressed'), 'false');
assert.equal(themeButtons[1].getAttribute('aria-pressed'), 'false');

// Simulate OS switching to light while in system mode
let renderCalls = 0;
const origRender = sandbox.window.viewer3d.render.bind(sandbox.window.viewer3d);
sandbox.window.viewer3d.render = () => { renderCalls++; origRender(); };
systemDark = false;
mqlListeners.forEach((fn) => fn({ matches: false }));
assert.equal(docEl.getAttribute('data-theme'), 'light');
assert.ok(renderCalls >= 1, 'Expected 3D viewer re-render on system theme change');
assert.ok(els['radar-svg'].innerHTML.includes('#E7E5E4'), 'Expected light radar grid color');

// Click explicit Dark button -> ignores subsequent system change
themeButtons[1].dispatch('click');
assert.equal(docEl.getAttribute('data-theme'), 'dark');
assert.equal(themeButtons[1].getAttribute('aria-pressed'), 'true');
assert.equal(themeButtons[2].getAttribute('aria-pressed'), 'false');
assert.ok(els['radar-svg'].innerHTML.includes('#292A30'), 'Expected dark radar grid color');

// Click explicit Light button
themeButtons[0].dispatch('click');
assert.equal(docEl.getAttribute('data-theme'), 'light');
assert.equal(themeButtons[0].getAttribute('aria-pressed'), 'true');

// System change while in explicit Light mode must NOT override Light
systemDark = true;
mqlListeners.forEach((fn) => fn({ matches: true }));
assert.equal(docEl.getAttribute('data-theme'), 'light');

// Click System button -> immediately adopts current OS theme (systemDark=true -> dark)
themeButtons[2].dispatch('click');
assert.equal(docEl.getAttribute('data-theme'), 'dark');
assert.equal(themeButtons[2].getAttribute('aria-pressed'), 'true');

const v = sandbox.window.viewer3d;
assert.equal(v.atoms.length, 3);
assert.equal(v.bonds.length, 2, 'Self-bond must be ignored and bond 2-4 preserved');
assert.ok(Math.abs(v.atoms[0].origX - (-100.1234)) <= 1e-4, 'Bad X: ' + v.atoms[0].origX);
assert.ok(Math.abs(v.atoms[0].origY - (-100.5678)) <= 1e-4, 'Bad Y: ' + v.atoms[0].origY);
assert.ok(Math.abs(v.atoms[0].origZ - 0.1234) <= 1e-4, 'Bad Z: ' + v.atoms[0].origZ);
assert.equal(v.atoms[0].symbol, 'Na');
assert.equal(v.atoms[0].meta.name, 'Na', 'Unknown element must not mislabel as Carbon');
assert.equal(v.atoms[1].symbol, 'Cl');
assert.equal(v.atoms[1].meta.name, 'Chlorine');
assert.equal(v.bonds[1].target, v.atoms[2], 'Bond 2-4 must target atom slot 4 despite skipped atom 3');
assert.ok(!els['hazard-statements'].innerHTML.includes('<script>'), 'Unescaped hazard HTML');
assert.ok(!els['properties-list'].innerHTML.includes('<img'), 'Unescaped SMILES HTML');
assert.ok(!els['radar-svg'].innerHTML.includes('NaN'), 'Non-numeric xlogp must not emit NaN in radar SVG');
assert.ok(!els['analogs-tbody'].innerHTML.includes('NaN'), 'Non-numeric similarity_score must not emit NaN%');
assert.ok(!els['bioassays-tbody'].innerHTML.includes('SameName Assay — SameName Assay'), 'Duplicate target/name must be collapsed');
assert.equal(els['ro5-status'].style.color, 'var(--viz-emerald)', 'Default compliant rule must render emerald');

// Verify 3rd atom click in measure mode starts a fresh measurement instead of getting stuck
sandbox.toggleMeasurement();
assert.equal(els['btn-measure'].getAttribute('aria-pressed'), 'true');
v.handleMeasureClick(v.atoms[0]);
v.handleMeasureClick(v.atoms[1]);
assert.equal(v.measureAtoms.length, 2);
v.handleMeasureClick(v.atoms[2]);
assert.equal(v.measureAtoms.length, 1);
assert.equal(v.measureAtoms[0], v.atoms[2]);

// Verify null SDF does NOT fabricate fake atoms, clears stale measure state, updates HUD, and unhides empty state
v.parseSDF(null);
assert.equal(v.atoms.length, 0);
assert.equal(v.measureAtoms.length, 0);
assert.equal(els['hud-atoms'].textContent, '0 Atoms');
assert.equal(els['viewer-empty-state'].hidden, false);

// Verify copyText does not throw when navigator.clipboard is missing
sandbox.copyText(makeEl('btn'), 'C/C=C\\\\C');
"""
    fouc_file = tmp_path / "fouc.js"
    fouc_file.write_text(fouc_code, encoding="utf-8")
    script_file = tmp_path / "extracted.js"
    script_file.write_text(main_code, encoding="utf-8")
    harness_file = tmp_path / "harness.js"
    harness_file.write_text(node_harness, encoding="utf-8")

    proc = subprocess.run(
        ["node", str(harness_file), str(fouc_file), str(script_file)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=30,
        check=False,
    )
    assert proc.returncode == 0, f"Node harness failed:\nstdout={proc.stdout}\nstderr={proc.stderr}"
