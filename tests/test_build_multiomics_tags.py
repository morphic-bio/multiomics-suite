"""Tag labels are checked against the pinned commit before any build."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from build_multiomics import verify_tag


def git(path, *args):
    return subprocess.check_output(['git', '-C', str(path), *args], text=True).strip()


class TagVerificationTests(unittest.TestCase):
    def setUp(self):
        self.temp = Path(tempfile.mkdtemp())
        self.addCleanup(subprocess.run, ['rm', '-rf', str(self.temp)])
        self.published = self.temp / 'published'
        subprocess.run(['git', 'init', '-q', str(self.published)], check=True)
        for name in ('first', 'second'):
            (self.published / name).write_text(name)
            git(self.published, 'add', name)
            git(self.published, '-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-q', '-m', name)
        self.second = git(self.published, 'rev-parse', 'HEAD')
        self.first = git(self.published, 'rev-parse', 'HEAD~1')
        self.override = self.temp / 'override'
        subprocess.run(['git', 'clone', '-q', str(self.published), str(self.override)], check=True)

    def tag(self, repo, commit, name='v1.0.0'):
        git(repo, '-c', 'user.name=t', '-c', 'user.email=t@t', 'tag', '-a', '-f', '-m', name, name, commit)

    def spec(self, commit):
        return {'repository': str(self.published), 'tag': 'v1.0.0', 'commit': commit}

    def test_published_tag_must_match(self):
        self.tag(self.published, self.second)
        self.assertEqual(verify_tag(self.spec(self.second), release=True), 'published:' + str(self.published))
        # A published tag on another commit fails, even with a matching local override.
        self.tag(self.override, self.first)
        with self.assertRaises(ValueError):
            verify_tag(self.spec(self.first), release=False, override=self.override)

    def test_unpublished_tag_verifies_only_in_a_development_override(self):
        self.tag(self.override, self.second)
        route = verify_tag(self.spec(self.second), release=False, override=self.override)
        self.assertEqual(route, 'local-override:' + str(self.override))
        for kwargs in ({'release': True, 'override': self.override}, {'release': False}):
            with self.assertRaises(ValueError):
                verify_tag(self.spec(self.second), **kwargs)
        self.tag(self.override, self.first)
        with self.assertRaises(ValueError):
            verify_tag(self.spec(self.second), release=False, override=self.override)

    def test_unreachable_repository_is_not_verification(self):
        spec = dict(self.spec(self.second), repository=str(self.temp / 'missing'))
        with self.assertRaises(ValueError):
            verify_tag(spec, release=True)

    def test_provided_component_must_also_match_its_tag(self):
        self.tag(self.published, self.second)
        spec = dict(self.spec(self.first), provided_by='chromap_suite:third_party/rapidmacs')
        with self.assertRaisesRegex(ValueError, 'resolves to'):
            verify_tag(spec, release=True)
        spec['commit'] = self.second
        self.assertEqual(verify_tag(spec, release=True), 'published:' + str(self.published))

    def test_provided_component_uses_its_parent_gitlink(self):
        spec = {'provided_by': 'chromap_suite:third_party/rapidmacs', 'tag': None, 'commit': self.first}
        self.assertEqual(verify_tag(spec, release=True), 'provided_by:chromap_suite:third_party/rapidmacs')


if __name__ == '__main__':
    unittest.main()
