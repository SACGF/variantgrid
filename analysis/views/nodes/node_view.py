from django import forms
from django.http.response import JsonResponse
from django.utils.safestring import mark_safe
from django.views.generic.edit import UpdateView

from analysis.enums import AnalysisTemplateType
from analysis.exceptions import NonFatalNodeError
from analysis.forms import ColumnSummaryForm, GraphTypeChoiceForm, SNPMatrixForm
from analysis.grids import VariantGrid
from analysis.models.nodes.node_utils import update_analysis
from library.django_utils import set_form_read_only
from library.django_utils.data_archive_mixin import DataArchivedError
from snpdb.enums import TagFilter
from snpdb.models.models_user_settings import AbstractNodeCountSettings, UserSettings
from snpdb.utils import get_all_tags_and_user_colors


class NodeView(UpdateView):
    def get(self, request, *args, **kwargs):
        self.object = self.get_object()
        if self.object.get_analysis_errors():
            # Node forms and grid columns are both built from analysis settings, so we can't build either.
            # Show the errors instead of failing to load - see the "errors" branch of base_editor.html
            return self.render_to_response({"errors": self.object.get_errors(flat=True)})
        return super().get(request, *args, **kwargs)

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        extra_filters = self.kwargs.get("extra_filters")
        # Tag colours in a node editor are the analysis' - the same ones its grid draws
        user_tag_colors = get_all_tags_and_user_colors(
            self.request.user, tag_config_collection=self.object.analysis.tag_config_collection)
        context.update({
            "node": self.object,
            "node_id": self.object.pk,
            "version_id": self.object.version,
            "user_tag_colors": user_tag_colors,
            "analysis_id": self.object.analysis_id,
            "annotation_version": self.object.analysis.annotation_version,
            "extra_filters": extra_filters,
            "extra_filters_label": AbstractNodeCountSettings.get_node_count_description(extra_filters),
            # (tag, node count label) so the banner can colour each tag of a multi-tag selection
            "extra_filters_tags": [(tag_id, TagFilter.label(tag_id))
                                   for tag_id in TagFilter.get_tag_ids(extra_filters)],
            'has_write_permission': self.object.analysis.can_write(self.request.user),
            "node_warnings": self.object.get_warnings(),
            "node_live_data_notes": self.object.get_live_data_notes(),
        })

        if configuration_errors := self.object._get_configuration_errors():
            context["node_warnings"] = list(context.get("node_warnings") or []) + configuration_errors

        try:
            grid = VariantGrid(self.request, self.object, extra_filters)
            rich_columns = grid.enabled_columns
            columns = [rc.name for rc in rich_columns]
            graph_form = GraphTypeChoiceForm(self.object, columns)
            if graph_form.has_graph_types:
                context['graph_form'] = graph_form

            context['column_summary_form'] = ColumnSummaryForm(rich_columns)
            context['snp_matrix_form'] = SNPMatrixForm(initial={'significant_figures': 2})

            user_settings = UserSettings.get_for_user(self.request.user)
            context["node_debug_tab"] = user_settings.node_debug_tab
        except NonFatalNodeError as ne:
            context["errors"] = [str(ne)]
        except DataArchivedError:
            # Configuration error already added to node_warnings above; skip the
            # grid-dependent context so the editor form still renders and the
            # user can fix the node (e.g. select a different cohort).
            pass
        return context

    def _get_form_initial(self):
        return {}

    def get_form_kwargs(self):
        kwargs = super().get_form_kwargs()
        initial = kwargs.get("initial", {})
        initial.update(self._get_form_initial())
        kwargs["initial"] = initial
        return kwargs

    def get_template_names(self):
        node_class = self.object.get_class_name().lower()
        return [f"analysis/node_editors/{node_class}_editor.html"]

    def post(self, request, *args, **kwargs):
        self.get_object().analysis.check_can_write(request.user)
        return super().post(request, *args, **kwargs)

    def form_valid(self, form):
        self.object = form.save(commit=False)
        self.object.queryset_dirty = True
        self.object.appearance_dirty = True
        self.object.save()

        update_analysis(self.object.analysis_id)  # Trigger update_node tasks
        return JsonResponse({})

    def get_form(self, form_class=None):
        """ When in AnalysisTemplate mode - want to add a widget wrapper """
        form = super().get_form(form_class=form_class)
        form.label_choices_for_viewer(self.request.user)

        # In templates, add a widget for analysis template variables for source nodes (sample etc input fields)
        if self.object.analysis.template_type == AnalysisTemplateType.TEMPLATE and self.object.is_source:
            for field_name, field in form.fields.items():
                if not field.widget.is_hidden:
                    if field_name in ["pedigree", "trio", "cohort", "source", "sample_gene_list"]:
                        field.required = False  # Need to be able to save if analysis variable
                        # The variable is keyed on the node field, which a picker may stand in for
                        self._monkey_patch_widget_render(field.widget,
                                                         form.get_analysis_variable_field(field_name))

        if form.instance.analysis.can_write(self.request.user):
            form.restrict_choices_to_editor(self.request.user)
        else:
            set_form_read_only(form)

        return form

    @staticmethod
    def _monkey_patch_widget_render(widget, variable_field: str):
        old_render = widget.render

        def render(self, name, value, attrs=None, renderer=None):
            html = old_render(name, value, attrs=attrs, renderer=renderer)
            button_id = f"id_{name}_template_variable_button"
            span_attributes_list = ["class=analysis-variable-node-field-wrapper",
                                    f"field='{variable_field}'"]
            span_attributes = " ".join(span_attributes_list)
            html = f"""
<span {span_attributes}>
<button type='button' class='add-analysis-variable-button btn btn-primary' id='{button_id}'>
<i class="fas fa-caret-square-up"></i>+
</button>
{html}
</span>"""
            return mark_safe(html)

        widget.render = render.__get__(widget, forms.Widget)
