from django.test import SimpleTestCase

from library.third_party import DEFAULT_STATIC_DIR, load_third_party, python_packages


class ThirdPartyManifestTest(SimpleTestCase):

    def _static_paths(self) -> list[str]:
        manifest = load_third_party()
        return [path for entry in manifest["static"] + manifest["credit"] for path in entry.get("paths", [])]

    def test_vendored_files_are_listed(self):
        """ Vendoring a library or font without crediting it fails here """
        listed = self._static_paths()
        for vendored_dir in ("js/lib", "fonts"):
            for child in sorted((DEFAULT_STATIC_DIR / vendored_dir).iterdir()):
                relative = str(child.relative_to(DEFAULT_STATIC_DIR))
                with self.subTest(path=relative):
                    self.assertTrue(any(relative == p or relative.startswith(p + "/") for p in listed),
                                    f"{relative} has no entry in variantgrid/third_party.toml")

    def test_listed_paths_exist(self):
        for path in self._static_paths():
            with self.subTest(path=path):
                self.assertTrue((DEFAULT_STATIC_DIR / path).exists())

    def test_python_packages_have_licences(self):
        for package in python_packages():
            with self.subTest(package=package.name):
                self.assertTrue(package.licence, "add it to [python_licence_overrides] in variantgrid/third_party.toml")
