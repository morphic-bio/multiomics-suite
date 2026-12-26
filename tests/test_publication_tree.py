"""Publication exclusions must survive deletion, renaming and history traversal."""
import importlib.util
from pathlib import Path
import subprocess
import tempfile
import unittest

source = Path(__file__).resolve().parents[1] / 'validation/single_run/release/check_publication_tree.py'
spec = importlib.util.spec_from_file_location('publication_guard', source)
guard = importlib.util.module_from_spec(spec)
spec.loader.exec_module(guard)


class PublicationTreeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.repo = Path(self.temp.name)
        self.git('init', '-q')
        self.git('config', 'user.name', 'Fixture')
        self.git('config', 'user.email', 'fixture@example.invalid')
        self.policy = {'forbidden_paths': ['withheld/*.sh'], 'forbidden_content': ['withheld-entry']}

    def tearDown(self):
        self.temp.cleanup()

    def git(self, *args):
        return subprocess.check_output(['git', '-C', str(self.repo), *args])

    def commit(self, name, content):
        path = self.repo / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
        self.git('add', '.')
        self.git('commit', '-qm', 'Add fixture')

    def test_clean_tree_and_history_pass(self):
        self.commit('public.txt', b'ordinary content\n')
        result = guard.audit(self.repo, 'HEAD', self.policy)
        self.assertTrue(result['pass'])
        self.assertEqual(result['reachable_commits_checked'], 1)

    def test_path_only_exclusion(self):
        self.commit('withheld/workflow.sh', b'ordinary content\n')
        result = guard.audit(self.repo, 'HEAD', self.policy)
        self.assertFalse(result['pass'])
        self.assertTrue(any(x['kind'] == 'path' and x['in_release_tree'] for x in result['findings']))

    def test_renamed_content_is_still_excluded(self):
        self.commit('ordinary.txt', b'withheld-entry\n')
        self.assertFalse(guard.audit(self.repo, 'HEAD', self.policy)['pass'])

    def test_deleted_content_in_parent_is_still_excluded(self):
        self.commit('ordinary.txt', b'withheld-entry\n')
        (self.repo / 'ordinary.txt').unlink()
        self.commit('public.txt', b'ordinary content\n')
        result = guard.audit(self.repo, 'HEAD', self.policy)
        self.assertFalse(result['pass'])
        self.assertEqual(result['reachable_commits_checked'], 2)

    def test_unreachable_private_branch_does_not_taint_public_line(self):
        self.commit('public.txt', b'ordinary content\n')
        public = self.git('rev-parse', 'HEAD').decode().strip()
        self.commit('ordinary.txt', b'withheld-entry\n')
        self.assertTrue(guard.audit(self.repo, public, self.policy)['pass'])

    def test_empty_policy_is_rejected(self):
        self.commit('public.txt', b'ordinary content\n')
        with self.assertRaises(ValueError):
            guard.audit(self.repo, 'HEAD', {})

    def test_content_spanning_reader_boundary_is_excluded(self):
        self.commit('ordinary.txt', b'x' * (1024 * 1024 - 4) + b'withheld-entry')
        self.assertFalse(guard.audit(self.repo, 'HEAD', self.policy)['pass'])

    def test_annotated_tag_message_is_excluded(self):
        self.commit('public.txt', b'ordinary content\n')
        self.git('tag', '-a', 'candidate', '-m', 'withheld-entry')
        result = guard.audit(self.repo, 'candidate', self.policy)
        self.assertFalse(result['pass'])
        self.assertTrue(any(x.get('object_type') == 'tag' for x in result['findings']))

    def test_clean_annotated_tag_passes(self):
        self.commit('public.txt', b'ordinary content\n')
        self.git('tag', '-a', 'candidate', '-m', 'ordinary message')
        self.assertTrue(guard.audit(self.repo, 'candidate', self.policy)['pass'])

    def test_identifying_filename_is_excluded(self):
        self.commit('withheld-entry.txt', b'ordinary content\n')
        self.assertFalse(guard.audit(self.repo, 'HEAD', self.policy)['pass'])


if __name__ == '__main__':
    unittest.main()
