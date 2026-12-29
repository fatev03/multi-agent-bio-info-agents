"""Offline checks for the project instructions and paired probe. No provider calls."""
import ast
import json
import re
import subprocess
import unittest

import probe


def flags(path):
    tree = ast.parse((probe.ROOT / path).read_text(encoding="utf-8"))
    return {arg.value for node in ast.walk(tree) if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute) and node.func.attr == "add_argument"
            for arg in node.args if isinstance(arg, ast.Constant) and isinstance(arg.value, str)}


class Harness(unittest.TestCase):
    def test_links_and_skill_names(self):
        for name, rel in probe.SOURCES.items():
            if name == "policy":
                continue
            path = probe.ROOT / rel
            source = path.read_text(encoding="utf-8")
            if path.name == "SKILL.md":
                self.assertEqual(source.splitlines()[1], "name: " + path.parent.name)
            for link in re.findall(r'\]\(([^)]+)\)', source):
                if not link.startswith("https://"):
                    self.assertTrue((path.parent / link).is_file(), link)

    def test_flags_match_this_checkout(self):
        for section, script in [("review", "scripts/run_critic.py"), ("geo", "scripts/run_geo.py")]:
            source = (probe.ROOT / probe.SOURCES[section]).read_text(encoding="utf-8")
            documented = set(re.findall(r"--[a-z][a-z-]*", source))
            self.assertTrue(documented)
            supported = flags(script) | {"--help"}  # argparse adds this automatically
            self.assertFalse(documented - supported, documented - supported)

    def test_registry(self):
        runner = (probe.ROOT / "scripts/run_geo.py").read_text(encoding="utf-8")
        registry = next(n for n in ast.parse(runner).body
                        if isinstance(n, ast.FunctionDef) and n.name == "registry")
        literals = {n.value for n in ast.walk(registry) if isinstance(n, ast.Constant)}
        for name in ("01_download/raw_selected_counts.csv", probe.EXPECTED["geo_input"]):
            self.assertIn(name, literals)
            self.assertIn(name, (probe.ROOT / probe.SOURCES["geo"]).read_text(encoding="utf-8"))

    def test_ablate_one_source(self):
        def docs(omit=None):
            return json.loads(probe.render(probe.ROOT, omit).split("\n", 2)[1])
        full = docs()
        for name, rel in probe.SOURCES.items():
            if name != "policy":
                self.assertEqual(docs(name), {k: v for k, v in full.items() if k != rel})

    def test_exact_scoring(self):
        self.assertEqual(probe.score(probe.EXPECTED)["misses"], [])
        self.assertEqual(probe.score(dict(probe.EXPECTED, receipt=0))["misses"], ["receipt"])
        self.assertEqual(probe.score({})["matched"], 0)
        with self.assertRaises(ValueError):
            json.loads('{"live":true,"live":false}', object_pairs_hook=probe.unique)

    def test_no_mcp_fallback(self):
        for symbol, filename in [("registry", "run_geo"), ("audit_receipt", "audit_claims"),
                                 ("verify_numeric_package", "visual_gate")]:
            path = f"scripts/{filename}.py"
            result = subprocess.check_output(
                ["git", "grep", "-l", f"^def {symbol}(", "--", "scripts/*.py"],
                cwd=probe.ROOT, text=True)
            self.assertIn(path, result.splitlines())


if __name__ == "__main__":
    unittest.main()
