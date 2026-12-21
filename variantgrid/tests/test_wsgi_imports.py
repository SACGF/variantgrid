"""
gunicorn imports variantgrid/wsgi.py before the app registry is ready, so a module wsgi.py imports at the top (the
startup refusals run after get_wsgi_application) must not import a model when it loads, or gunicorn dies with
AppRegistryNotReady. Tests run with apps already loaded, so only a fresh interpreter catches it.
"""
import ast
import os
import subprocess
import sys
from pathlib import Path

from django.conf import settings
from django.test import SimpleTestCase


class WsgiImportsBeforeSetupTest(SimpleTestCase):

    @staticmethod
    def _wsgi_project_modules() -> list[str]:
        wsgi_path = Path(settings.BASE_DIR) / "variantgrid" / "wsgi.py"
        tree = ast.parse(wsgi_path.read_text())
        modules = [node.module for node in tree.body if isinstance(node, ast.ImportFrom) and node.module]
        return [m for m in modules if not m.startswith("django")]

    def test_wsgi_imports_load_before_setup(self):
        modules = self._wsgi_project_modules()
        self.assertTrue(modules)
        env = {**os.environ, "DJANGO_SETTINGS_MODULE": os.environ.get("DJANGO_SETTINGS_MODULE", "variantgrid.settings")}
        for module in modules:
            with self.subTest(module):
                result = subprocess.run([sys.executable, "-c", f"import {module}"], cwd=settings.BASE_DIR, env=env,
                                        capture_output=True, text=True, check=False)
                self.assertEqual(0, result.returncode, result.stderr[-2000:])
