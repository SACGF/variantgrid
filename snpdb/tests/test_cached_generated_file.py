import os
import tempfile

from django.test import TestCase, override_settings

from library.vg.page import quiet_side_effects
from library.vg.page_js import release_stubbed_tasks
from snpdb.models.models import CachedGeneratedFile
from snpdb.tasks.graph_generation_task import generate_graph


class CachedGeneratedFileTest(TestCase):

    def test_launch_with_celery_stubbed_by_vg_page_is_left_queued(self):
        """ vg page --js-writes-to-database stubs send_task: the row must save as a task no worker has picked up #3057 """
        task = generate_graph.si("snpdb.graphs.graphcache.CacheableGraph")
        with quiet_side_effects():
            cgf = CachedGeneratedFile.get_or_create_and_launch("agent_test_graph", "agent_test_hash", task)
        cgf.refresh_from_db()
        self.assertTrue(cgf.task_id)
        self.assertIsNone(cgf.generate_end)
        self.assertIsNone(cgf.filename)

    def test_release_stubbed_tasks_drops_the_row_so_the_next_request_relaunches(self):
        """ A row waiting on a task no worker runs would show "generating" to every user, as nothing is rolled back #3057 """
        task = generate_graph.si("snpdb.graphs.graphcache.CacheableGraph")
        task_ids = set()
        with quiet_side_effects(task_ids=task_ids):
            stubbed = CachedGeneratedFile.get_or_create_and_launch("agent_test_graph", "agent_test_hash", task)
        untouched = CachedGeneratedFile.objects.create(generator="agent_test_graph", params_hash="other_hash",
                                                       task_id="agent_test_real_task")

        self.assertEqual(release_stubbed_tasks(task_ids), [])
        self.assertFalse(CachedGeneratedFile.objects.filter(pk=stubbed.pk).exists())
        self.assertTrue(CachedGeneratedFile.objects.filter(pk=untouched.pk).exists())

    def test_delete_leaves_a_file_outside_media_root(self):
        """ A row pointing at another checkout's MEDIA_ROOT (a worktree sharing the database) must not delete its file """
        with tempfile.TemporaryDirectory() as other_media_root, tempfile.TemporaryDirectory() as media_root:
            filename = os.path.join(other_media_root, "graph.png")
            with open(filename, "w") as f:
                f.write("x")
            cgf = CachedGeneratedFile.objects.create(generator="agent_test_graph", params_hash="agent_test_hash",
                                                     filename=filename)
            with override_settings(MEDIA_ROOT=media_root):
                self.assertTrue(cgf.file_missing)
                cgf.delete()
            self.assertTrue(os.path.exists(filename))
