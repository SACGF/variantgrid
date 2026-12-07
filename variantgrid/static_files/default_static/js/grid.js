/* The node grid's <table>. One per node-version pane, so it's looked up inside the pane rather
   than by id alone - a stale pane may still be in the DOM while the next one loads. */
function getGrid(nodeId, unique_code) {
	return $("#grid-" + nodeId, "#" + unique_code);
}

// The DataTableDefinition driving a node's grid, by node id - set by setupNodeGrid
const nodeGridDefinitions = {};

function getNodeGridDefinition(nodeId) {
	return nodeGridDefinitions[nodeId];
}

function getNodeDataTable(nodeId, unique_code) {
	const table = getGrid(nodeId, unique_code);
	if (table.length && $.fn.DataTable.isDataTable(table)) {
		return table.DataTable();
	}
	return null;
}

function getAnalysisDownloadTracker() {
	return getAnalysisWindow().analysisDownloadTracker;
}

/* Everything a node export is identified by, plus the URL that launches it. Built off the grid's live
   ajax params so the export sees whatever the user has filtered the grid down to.

   Works before the rows have ever been fetched: the placeholder on a big node offers CSV/VCF without
   the user loading the grid, so the params come from the definition's postData when the table has
   yet to make a request. Paging and sorting are dropped - the export orders by genome position. */
function nodeGridExportInfo(analysisId, nodeId, unique_code, export_type, use_canonical_transcripts, caption) {
	const definition = getNodeGridDefinition(nodeId);
	const serverParams = definition && definition.serverParams;  // null until the definition has loaded
	const dataTable = getNodeDataTable(nodeId, unique_code);
	// A deferred table is built before it makes a request, and DataTables has no params for it until then
	const ajaxParams = dataTable && dataTable.ajax.params();
	let gridParams = {};
	if (ajaxParams) {
		gridParams = $.extend({}, ajaxParams);
	} else if (serverParams) {
		gridParams = $.extend({}, serverParams.postData);
	}
	delete gridParams['start'];
	delete gridParams['order[0][column]'];
	delete gridParams['order[0][dir]'];
	delete gridParams['length'];  // the export is unpaged
	gridParams['export_type'] = export_type;
	if (use_canonical_transcripts) {
		gridParams['use_canonical_transcripts'] = true;
	}

	const gridCaption = (serverParams && serverParams.gridName) || ("Node " + nodeId);
	return {
		nodeId: nodeId,
		nodeVersion: gridParams['version_id'],
		exportType: export_type,
		useCanonicalTranscripts: Boolean(use_canonical_transcripts),
		gridParams: gridParams,
		caption: caption || export_type.toUpperCase(),
		label: `${gridCaption} (${export_type.toUpperCase()})`,
		url: Urls.node_grid_export(analysisId) + "?" + EncodeQueryData(gridParams),
	};
}

function export_grid(analysisId, nodeId, unique_code, export_type, use_canonical_transcripts) {
	const info = nodeGridExportInfo(analysisId, nodeId, unique_code, export_type, use_canonical_transcripts);
	const tracker = getAnalysisDownloadTracker();
	if (tracker) {
		tracker.download(info);
	} else {
		window.location = info.url;
	}
}

/* Keep a download button in sync with its export - a spinner and percentage while it runs, then a
   download icon. Safe to call for a node whose export was never started. */
function registerNodeGridDownloadButton(element, analysisId, nodeId, unique_code, export_type,
                                        use_canonical_transcripts, caption) {
	const tracker = getAnalysisDownloadTracker();
	if (tracker) {
		// Resolve here - in dual screen mode the tracker lives in the other window's document
		tracker.registerButton($(element), function() {
			return nodeGridExportInfo(analysisId, nodeId, unique_code, export_type,
			                          use_canonical_transcripts, caption);
		});
	}
}

function load_variant_details(variant_id) {
    const aWin = getAnalysisWindow();
    let variant_details_url = Urls.view_variant(variant_id);
    if (aWin.ANALYSIS_SETTINGS) {
        if (aWin.ANALYSIS_SETTINGS.open_variant_details_in_new_window) {
            const newWin = aWin.open(variant_details_url, '_blank');
            newWin.focus();
            return;
        } else {
            const annotation_version_id = aWin.ANALYSIS_SETTINGS["annotation_version"];
            if (annotation_version_id) {
                variant_details_url = Urls.variant_details_annotation_version(variant_id, annotation_version_id);
            }
        }
    }
    // Horizontal mode gives each variant its own closable tab, leaving the node editor where it was
    if (typeof openVariantDetailsTab === "function" && openVariantDetailsTab(variant_id, variant_details_url)) {
        return;
    }
    const editorContainer = $("#node-editor-container");
    editorContainer.html('<div class="editor-loading"><i class="fa fa-spinner"></i> Loading variant details...</div>');
    editorContainer.load(variant_details_url);
}

const GENE_LEVEL_CONTIG_NAME = "GENE_LEVEL";  // @see snpdb/gene_level_variants.py

// Expand renderer for the variant grids (@see AbstractVariantGrid), kwargs: {annotationVersionId}. The
// identifiers come from the server for the grid's annotation version; the actions are built here so
// IGV follows ANALYSIS_SETTINGS.show_igv_links like the rest of the page
function variantGridRowDetail(rowData, ctx) {
    const annotationVersionId = ctx.kwargs.annotationVersionId;
    const variantId = rowData["id"];
    const detail = $('<div>', {class: 'variant-row-detail'});
    const fragment = $('<div>', {class: 'variant-row-detail-fragment', text: 'Loading...'});
    loadAjaxBlock(fragment, Urls.variant_grid_row_detail(variantId, annotationVersionId))
        .done(() => renderIgvLocusLinks(fragment));

    const actions = $('<div>', {class: 'variant-row-detail-actions'});
    actions.append($('<a>', {href: `javascript:load_variant_details(${variantId});`, text: 'Details'}));
    actions.append($('<a>', {href: Urls.view_variant(variantId), target: '_blank', text: 'Open in new tab'}));
    const igvUrl = variantRowIgvUrl(rowData);
    if (igvUrl) {
        actions.append($('<a>', {href: igvUrl, text: 'IGV'}));
    }
    detail.append(fragment, actions);
    return detail;
}

function getAnalysisWindow() {
    let aWin = window;
    if (typeof _getAnalysisWindow !== "undefined") {
        try {
            // Not sure what's going on here (leaking between tabs?) but I very rarely get
            // Error: Uncaught SecurityError: Blocked a frame with origin "X" from accessing a cross-origin frame.
            aWin = _getAnalysisWindow();
        } catch(e) {
            if (typeof RAISED_GET_ANALYSIS_WINDOW_JS_ERROR == "undefined") {
                RAISED_GET_ANALYSIS_WINDOW_JS_ERROR = true;
                console.log(e);
                const exception_string = e.message + '\n' + e.stack;
                createJSEvent(exception_string, 'W', true); // log to server
            }
        }
    } 
    return aWin;
}


function getViewVariantUrl(variantLink) {
    const variantId = $(variantLink).parent(".variant_id-container").attr("variant_id");
    return Urls.view_variant(variantId);
}

function setFullscreenVariantLink() {
    const url = getViewVariantUrl(this);
    $(this).attr('href', url);
}

function restoreVariantLink() {
    const orig_href = $(this).attr('orig_href');
    $(this).attr('href', orig_href);
}

// A variant link's href is javascript:load_variant_details() so a left click opens it in the analysis editor,
// but right/middle click (open in new tab) needs the real URL. Delegated, so every grid rendering
// VariantGridFormat.representativeVariant gets it - not only the analysis node grids (#2608)
$(document).on("contextmenu mouseup", "a.variant-link", setFullscreenVariantLink);
$(document).on("click mouseout", "a.variant-link", restoreVariantLink);


function createGridLink(title, url, contents, extraLinkClasses, extraIconClasses) {
    let linkCSS = ['grid-link'];
    if (extraLinkClasses) {
        linkCSS = linkCSS.concat(extraLinkClasses);
    }
    let iconCSS = ['grid-link-icon', 'user-tag-colored'];
    if (extraIconClasses) {
        iconCSS = iconCSS.concat(extraIconClasses);
    }

    const gridBox = "<div class='" + iconCSS.join(' ') + "'>" + contents + "</div>";
    const link = $("<a/>").attr({
        "class": linkCSS.join(' '),
        "title": title,
        "orig_href": url,
        "href": url
    });
    link.append(gridBox);
    return link.prop("outerHTML");
}

/* Filter child nodes are raised from cells in the grid (gene symbols) and from the column summary
   table, so the node comes from whichever node the data container is showing rather than from the
   editor that happens to be loaded */
function createFilterChild(columnName, columnFilter) {
    const nodeId = $("#node-data-container").attr("node_id");
    if (!nodeId) {
        return;
    }
    $.ajax({
        type: "POST",
        data: {column_name: columnName, column_filter: columnFilter},
        url: Urls.create_filter_child(ANALYSIS_ID, nodeId),
        success: getAnalysisWindow().addConnectedNode,
    });
}

// Read with attr() rather than data(), which would turn a "null" filter value into null
$(document).on("click", ".create-filter-child", function() {
    const link = $(this);
    createFilterChild(link.attr("data-column-name"), link.attr("data-column-filter"));
});

function inAnalysis() {
    // Variant selection and filter child links are wired up by the analysis page - other pages showing
    // the same grids (sample variants tab, variantopedia) render them read only
    return typeof ANALYSIS_ID !== "undefined";
}


// The tag entry widget is a full sized select2 - loaded into the cell it opened the row (and so
// every row height below it) right up, so it floats over the grid anchored to the + it came from
function showTagAutocomplete(variantId) {
    const addTagButton = $(".show-tag-autocomplete[variant_id=" + variantId + "]");
    const cell = addTagButton.parent();
    // The grid the + was clicked in is the node the tagging is about - the data container's node_id
    // is cleared whenever the editor is replaced, and a tagging without a node never learns its sample
    const nodeId = addTagButton.closest("table.grid").attr("node_id");

    const panel = $("<div/>", {"class": "variant-tag-entry"});
    // The panel is anchored off the button's rect, so it can only be hidden once that has been taken
    FloatingPanel.show(panel, addTagButton[0], {onHide: function() {
        addTagButton.show();
    }});
    addTagButton.hide();

    panel.load(Urls.tag_autocomplete_form(), function() {
        const tagSelect = $("select#id_tag", panel);
        colorTagAutocompleteResults(tagSelect);
        tagSelect.change(function() {
            const tag = $(this).val();
            if (tag) {
                const successFunc = function (response) {
                    appendVariantTaggingPill(cell, variantId, tag, response);
                    FloatingPanel.hide();
                };
                addVariantTag(variantId, nodeId, tag, successFunc);
            }
        });

        // Can't call open() until element is fully initialised
        $(document).off("dal-element-initialized.tagEntry").on("dal-element-initialized.tagEntry", function (e) {
            if (e.detail.element == tagSelect[0]) {
                tagSelect.select2("open").trigger("focus");
            }
        });
    });
}


/* The pill a tagging leaves in the cell, whether it came from the autocomplete or a quick tag's (+).
   The click lands on this node's proband's tagging, so a pill is only drawn where a row was made */
function appendVariantTaggingPill(cell, variantId, tag, response) {
    if (!(response && response.created)) {
        return;
    }
    const tagging = response.variant_tag;
    // setVariantTag has already recorded the sample's name by the time this runs
    const options = variantTaggingPillOptions(tagging, getAnalysisWindow().analysisSamples || {}, false);
    options.variantTagId = tagging.id;
    const newTag = $(getVariantTagHtml(variantId, tag, false, options));
    newTag.click(tagClickHandler);
    cell.append(newTag);
    fitGridTags(cell);
}


/* One of the tags colours page's quick tags - tagging with it takes the single click (#1888).
   @see VariantGridFormat.tags for the buttons, render_variant_quick_tags for which tags get one */
function quickTagClickHandler() {
    const button = $(this);
    const variantId = button.attr("variant_id");
    const tag = button.attr("tag_id");
    // The grid the + was clicked in is the node the tagging is about - @see showTagAutocomplete
    const nodeId = button.closest("table.grid").attr("node_id");
    const cell = button.parent();
    addVariantTag(variantId, nodeId, tag, function(response) {
        appendVariantTaggingPill(cell, variantId, tag, response);
    });
}


/* Tag colours are CSS (.tagged-<tag> > .user-tag-colored - @see render_tag_styles_and_formatter), so a
   dropdown entry draws in its tag's colour once it carries the same markup a grid tag does. select2
   redraws its list on every keystroke, so watch it rather than decorating once */
function colorTagAutocompleteResults(tagSelect) {
    function decorate(resultsList) {
        // select2 keeps a result's data in its own cache keyed off data-select2-id, not jQuery's store
        const select2Utils = $.fn.select2.amd.require("select2/utils");
        $("li.select2-results__option", resultsList).each(function() {
            const option = $(this);
            const tag = (select2Utils.GetData(this, "data") || {}).id;
            if (!tag || option.children(".grid-tag").length) {
                return;  // a message row ("Searching...", "No results"), or already drawn
            }
            option.empty().append($("<span/>", {class: "grid-tag tagged-" + tag})
                                      .append($("<span/>", {class: "user-tag-colored", text: tag})));
        });
    }

    tagSelect.on("select2:open", function() {
        const resultsList = $("#select2-" + tagSelect.attr("id") + "-results");
        if (!resultsList.length) {
            return;
        }
        decorate(resultsList);
        const observer = new MutationObserver(function() {
            decorate(resultsList);
        });
        observer.observe(resultsList[0], {childList: true});
        tagSelect.one("select2:close", function() {
            observer.disconnect();
        });
    });
}


/* options: tagLabel (HTML - escape the tag in it - defaults to the tag), extraClasses, title, variantTagId (the tagging the
   pill is - what the X deletes) and marker (icon classes drawn after the label, saying whose tagging
   it is - @see VariantGridFormat.tags) */
function getVariantTagHtml(variantId, tag, readOnly, options) {
    options = options || {};
    const tagLabel = typeof(options.tagLabel) === 'undefined' ? escapeHtml(tag) : options.tagLabel;
    const title = typeof(options.title) === 'undefined' ? `Tagged as ${tag}` : options.title;
    const outerClasses = ["grid-tag", "tagged-" + escapeHtml(tag)];
    if (!readOnly) {
        outerClasses.push("grid-tag-deletable");
    }
    if (options.extraClasses) {
        outerClasses.push(...options.extraClasses);
    }
    // A tagging's own pk - the analysis grid's X removes that one tagging, not every tagging of the tag
    const pkAttr = options.variantTagId ? ` variant_tag_id='${escapeHtml(options.variantTagId)}'` : "";
    const marker = options.marker ? `<i class='grid-tag-sample-marker ${options.marker}'></i>` : "";
    // A delay so moving the mouse across a row of tags doesn't pop up a tooltip over the rows below for each
    return `<span class='${outerClasses.join(' ')}' title='${escapeHtml(title)}' data-delay='{"show": 500, "hide": 0}' variant_id='${escapeHtml(variantId)}' tag_id='${escapeHtml(tag)}'${pkAttr}><span class='user-tag-colored'>${tagLabel}${marker}</span></span>`;
}


// The sample the grid's pills are read against - the node the grid is showing is about one study.
// @see node_data_grid.html / sample_variants_tab.html
function getNodeProbandSampleId() {
    return typeof(nodeProbandSampleId) === 'undefined' ? null : nodeProbandSampleId;
}


// The patient the grid's pills are read against - a node above sample level is about a person without
// being about one of their VCFs. @see node_data_grid.html
function getNodeProbandPatientId() {
    return typeof(nodeProbandPatientId) === 'undefined' ? null : nodeProbandPatientId;
}


/* How a tagging reads on its pill: a tagging that names someone - a sample, or just the patient - always
   says who, and one made for someone other than who the grid is about is boxed as well: it isn't this
   proband's to-do. Returns the marker/title getVariantTagHtml takes - @see VariantGridFormat.tags */
function variantTaggingPillOptions(tagging, sampleNames, readOnly) {
    const probandSampleId = getNodeProbandSampleId();
    const tag = tagging.tag;
    if (tagging.sample) {
        const options = {marker: "fas fa-user",
                         title: `Tagged as ${tag} for ${sampleNames[tagging.sample] || "another sample"}`};
        if (probandSampleId && tagging.sample !== probandSampleId) {
            options.marker += " grid-tag-sample-other";
            options.title += ` - not ${sampleNames[probandSampleId] || "this node's sample"}`;
        }
        return options;
    }
    if (tagging.patient) {
        const probandPatientId = getNodeProbandPatientId();
        const options = {marker: "fas fa-user",
                         title: `Tagged as ${tag} for ${tagging.patient_name || "another patient"}`};
        if (probandPatientId && tagging.patient !== probandPatientId) {
            options.marker += " grid-tag-sample-other";
            options.title += " - not this node's patient";
        }
        return options;
    }
    if (probandSampleId) {
        let title = `Tagged as ${tag}, no sample`;
        if (!readOnly) {
            title += ` - tag here to make one for ${sampleNames[probandSampleId] || "this sample"}`;
        }
        return {marker: "far fa-user", title: title};
    }
    return {title: `Tagged as ${tag}`};
}


// Tags with no entry in variantTagOrder sort as 0, ties broken alphabetically.
// Customised per-collection on the tag colors page - see issue #343
// getTag pulls the tag out of an entry - the analysis grid sorts taggings, not tag names
function sortVariantTags(aWin, tagList, getTag) {
    const tagOrder = aWin.variantTagOrder || {};
    const tagOf = getTag || function(entry) { return entry; };
    return tagList.slice().sort(function(a, b) {
        const tagA = tagOf(a);
        const tagB = tagOf(b);
        const diff = (tagOrder[tagA] || 0) - (tagOrder[tagB] || 0);
        if (diff) {
            return diff;
        }
        return tagA.localeCompare(tagB);
    });
}


function disarmVariantTags(except) {
    let armed = $(".grid-tag-armed");
    if (except) {
        armed = armed.not(except);
    }
    armed.removeClass("grid-tag-armed").children(".grid-tag-delete").remove();
    setTagTooltipEnabled(armed, true);
}


// The X sits inside the tag, so moving onto it never leaves the tag - an armed tag's own tooltip is off,
// or it shows over the X's along with it
function setTagTooltipEnabled(gridTags, enabled) {
    gridTags.each(function() {
        const tooltip = $(this).data("bs.tooltip");
        if (tooltip) {
            if (enabled) {
                tooltip.enable();
            } else {
                tooltip.hide();
                tooltip.disable();
            }
        }
    });
}


// Click a tag to arm it, then click the X to delete. The X is drawn over the tag's right end rather
// than given room inside it - arming resizes nothing, so the grid doesn't reflow, and the X stays
// inside the clipped cell no matter how long the tag name is
function tagClickHandler() {
    const gridTag = $(this);
    if (gridTag.hasClass("grid-tag-armed")) {
        disarmVariantTags();
        return;
    }
    disarmVariantTags(gridTag);
    gridTag.addClass("grid-tag-armed");
    setTagTooltipEnabled(gridTag, false);

    const deleteButton = $("<i/>", {"class": "grid-tag-delete fa-solid fa-circle-xmark",
                                    "title": "Remove tag"});
    deleteButton.click(function(event) {
        event.stopPropagation();
        const removeTagCallback = function () {
            const gridTags = gridTag.parent();
            gridTag.remove();
            fitGridTags(gridTags);
        };
        removeVariantTag(gridTag.attr('variant_id'), gridTag.attr('tag_id'),
                         gridTag.attr('variant_tag_id'), removeTagCallback);
    });
    gridTag.append(deleteButton);
}


/* A cell's tags share its width rather than running past the column edge: when they don't all fit,
   every tag is capped at the same width - the widest that still fits them all - so the longest names
   give way first and a short one keeps its whole name. As the cap narrows past reading, a tag is just
   its colour; the names are in the tooltips, and hovering lifts the set out at full size.
   Measured from the tags' own widths against the cell's, and redone whenever a cell's tags change or
   its width does - a column dragged wider or narrower, or a grid drawn while hidden getting a width
   once it's shown. @see .grid-tags */
const gridTagsCellWidths = new WeakMap();
const gridTagsCellObserver = new ResizeObserver(function(entries) {
    const resized = [];
    for (const entry of entries) {
        const width = entry.contentRect.width;
        if (width !== gridTagsCellWidths.get(entry.target)) {  // Not a height change, or re-observing
            gridTagsCellWidths.set(entry.target, width);
            if (width > 0) {
                resized.push(entry.target);
            }
        }
    }
    if (resized.length) {
        fitGridTags($(resized).children(".grid-tags"));
    }
});

// Observing a cell fits it (a first observation always reports), so this is also how a draw's cells are fitted
function observeGridTagsCells() {
    gridTagsCellObserver.disconnect();  // Drops the cells earlier draws removed
    $(".grid-tags").parent().each(function() {
        gridTagsCellObserver.observe(this);
    });
}

function fitGridTags(containers) {
    const MIN_TAG_WIDTH = 6;
    const COMPACT_TAG_WIDTH = 24;  // Narrower than this a tag shows no text - an ellipsis alone reads as noise
    // Measure every cell, then change every cell, so the grid lays out twice rather than once a cell
    containers.removeClass("grid-tags-crowded grid-tags-compact").addClass("grid-tags-measuring");
    const capsByContainer = containers.get().map(function(container) {
        const cell = container.parentElement;
        if (!cell.clientWidth) {
            return undefined;
        }
        const cellStyle = getComputedStyle(cell);
        let available = cell.clientWidth - parseFloat(cellStyle.paddingLeft) - parseFloat(cellStyle.paddingRight);
        const tagWidths = [];
        for (const item of container.children) {
            if (item.classList.contains("grid-tag")) {
                tagWidths.push(item.offsetWidth);
            } else {
                available -= item.offsetWidth;  // Quick tag buttons keep their size
            }
        }
        return gridTagWidthCap(tagWidths, available);
    });
    containers.removeClass("grid-tags-measuring");
    containers.each(function(i) {
        const cap = capsByContainer[i];
        if (cap !== undefined && cap !== null) {  // undefined: no width yet, the observer fits it when it has one
            const width = Math.max(cap, MIN_TAG_WIDTH);
            this.style.setProperty("--grid-tag-cap", width + "px");
            $(this).addClass("grid-tags-crowded").toggleClass("grid-tags-compact", width < COMPACT_TAG_WIDTH);
        }
    });
}


/* The one width every tag is capped at so they all fit in available, or null when they fit as they are.
   Tags narrower than the cap keep their own width and leave the rest to share what they don't use */
function gridTagWidthCap(tagWidths, available) {
    const total = tagWidths.reduce((sum, width) => sum + width, 0);
    if (total <= available) {
        return null;
    }
    const widths = [...tagWidths].sort((a, b) => a - b);
    let remaining = available;
    for (let i=0 ; i<widths.length ; ++i) {
        const share = Math.floor(remaining / (widths.length - i));
        if (widths[i] > share) {
            return share;
        }
        remaining -= widths[i];
    }
    return null;
}


// Kicked off after every grid draw, alongside the page's own gridComplete
function gridCompleteExtra() {
    FloatingPanel.hide();  // A tag entry or sort menu raised off the last draw's cells is stale now
    observeGridTagsCells();
    const aWin = getAnalysisWindow();
    if (!aWin.variantTagsReadOnly) {
        $(".grid-tag-deletable").click(tagClickHandler);
        $(".quick-tag").click(quickTagClickHandler);
        // Namespaced + off first as this runs after every draw
        $(document).off("click.gridTagDisarm").on("click.gridTagDisarm", function(event) {
            if (!$(event.target).closest(".grid-tag").length) {
                disarmVariantTags();
            }
        });
    }
}


/* The node views and grid endpoints are cached in the browser for a week, so their URLs carry
   settings.CACHE_VERSION - bumping it makes every client fetch them again (#382). The row requests
   get it from the definition's postData (@see VariantGrid.post_data) */
function cacheVersionedUrl(url, cacheVersion) {
    return url + "?" + EncodeQueryData({cache_version: cacheVersion});
}


/* The analysis node grid. Two endpoints: config_url answers the table definition (columns, widths,
   renderers - it varies by node version, so it caches with the node) and the handler serves the rows
   for the whole analysis. The node's own state - node_id, version_id, ccc_id, ccc_version_id,
   extra_filters, zygosity_samples_hash and a FilterNode's filters - comes back on the definition as
   'postData' and goes up as the ajax params of every row request.

   autoLoad false builds the table but holds the row query back until loadNodeGridData() asks for it,
   which is how a node over the auto-load row count waits behind its placeholder.

   Resolves once the table is built (or the definition reported node errors), so the caller can wire
   up its row interactions. */
function setupNodeGrid(config_url, handler_url, analysisId, nodeId, versionId, unique_code,
                       gridComplete, gridLoadError, on_error_function, autoLoad) {
    if (typeof autoLoad === "undefined") { autoLoad = true; }

    const definition = new DataTableDefinition({
        dom: getGrid(nodeId, unique_code),
        definitionUrl: config_url,
        url: handler_url,
        data: function(data) {
            // FilterNode rules are saved against the node, so they ride along with its other state
            return $.extend({}, definition.serverParams.postData);
        },
        onDefinition: function(defn) {
            if (defn.errors) {
                on_error_function(defn.errors);
                return false;
            }
            return true;
        },
        onData: function(json) {
            if (json.non_fatal && json.deleted_nodes) {
                deleteNodesFromDOM(json.deleted_nodes);
                if (json.message) {
                    $("#node-editor-container").text(json.message);
                }
            }
        },
        onBeforeSend: function(jqXHR) {
            window.activeGridRequestXHR = jqXHR;
        },
        onLoadError: gridLoadError,
    });
    nodeGridDefinitions[nodeId] = definition;

    // Only one node grid query at a time - a user clicking through nodes would otherwise leave
    // several multi-minute queries running against each other
    if (window.activeGridRequestXHR) {
        window.activeGridRequestXHR.abort();
        window.activeGridRequestXHR = null;
    }

    return definition.setup().then(function(built) {
        if (!built) {
            return null;  // node errors - on_error_function has already put them on the page
        }
        if (built !== definition) {
            // Another load of this node is already driving the table - leave its definition and row
            // handlers alone rather than doubling them up
            nodeGridDefinitions[nodeId] = built;
            return null;
        }
        const dataTable = built.dataTable;
        dataTable.on('draw.dt', function() {
            gridComplete();
            gridCompleteExtra();
        });
        if (autoLoad) {
            loadNodeGridData(nodeId, unique_code);
        } else {
            // The rows are being held back, but the table itself is up - say so, or the editor's
            // everythingLoaded (which waits on both halves) sits behind its overlay until the user
            // clicks "Show grid". gridComplete tells the two apart with nodeGridHasData()
            gridComplete();
            gridCompleteExtra();
        }
        return built;
    });
}

/* Fire the row query for a node whose table was built but held back (@see setupNodeGrid autoLoad).
   Returns false when there's no table to load - node errors, or the pane was replaced */
function loadNodeGridData(nodeId, unique_code) {
    const dataTable = getNodeDataTable(nodeId, unique_code);
    if (dataTable) {
        dataTable.ajax.reload();
    }
    return Boolean(dataTable);
}

// True once the grid has actually fetched rows - a built-but-deferred table has made no request
function nodeGridHasData(nodeId, unique_code) {
    const dataTable = getNodeDataTable(nodeId, unique_code);
    return Boolean(dataTable && dataTable.ajax.json());
}

function gridLoadError(jqXHR, textStatus, errorThrown) {
    if (errorThrown == "abort") {
        console.log("task aborted...");
        return; // manually aborted
    }
    let errorMessage = errorThrown;
    const rj = jqXHR.responseJSON;
    if (rj) {
        if (rj.message) {
            errorMessage = rj.message;
        }
    }

    const ec = $("#error-container");
    ec.empty();
    ec.html("<ul class='messages'><li class='error'>Grid failed to load due to: " + escapeHtml(errorMessage) + "</li></ul>");
    $("#node-data-container").empty();
    hideLoadingOverlay();
    if (typeof hideGridLoadingOverlay === 'function') {
        hideGridLoadingOverlay();  // clear the grid-only overlay from a deferred "Show grid" load
    }
}

