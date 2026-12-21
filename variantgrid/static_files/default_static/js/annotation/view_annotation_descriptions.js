// @ts-check
// annotation/templates/annotation/view_annotation_descriptions.html
// Each example cell is drawn by the grid's own client renderer from the column definition and
// fictional row the view built - the same path DataTableDefinition takes, minus DataTables
// @see snpdb/grid_columns/composite_examples.py
function setupExampleCell(table, exampleExtra) {
    const col = table.data("columnJson");
    const row = table.data("rowJson");
    const th = table.find("thead th");
    th.html(col.label);
    if (col.headerTitle) {
        th.attr("title", col.headerTitle);
    }
    if (col.width) {
        th.css("width", col.width);
    }

    let html = row[col.data];
    if (col.render) {
        html = resolveFunctionName(col.render)(row[col.data], "display", row, {extra: exampleExtra, kwargs: col.renderKwargs || null});
        if (html instanceof jQuery) {
            html = html.prop("outerHTML");
        }
    }
    const td = table.find("tbody td");
    td.html(html == null ? "" : String(html));
    // The cell is a picture of a fictional variant - nothing in it goes anywhere
    td.find("a").removeAttr("href").removeAttr("target").removeAttr("orig_href");

    if (!col.sortMenu || !col.sortMenu.length) {
        return;
    }
    const menu = $('<span>', {class: 'dt-sort-menu'});
    const toggle = $('<a>', {class: 'dt-sort-menu-toggle', href: 'javascript:void(0)',
                             title: 'Sort this column by', text: '\u25be'});
    const items = $('<div>', {class: 'dropdown-menu dt-sort-menu-items'});
    for (const entry of col.sortMenu) {
        $('<a>', {class: 'dropdown-item', href: 'javascript:void(0)', text: entry.label})
            .on('click', function(event) {
                event.stopPropagation();
                FloatingPanel.hide();
            }).appendTo(items);
    }
    toggle.on('click', function(event) {
        event.stopPropagation();
        if (FloatingPanel.isShowing(items)) {
            FloatingPanel.hide();
        } else {
            FloatingPanel.show(items, this, {alignRight: true});
        }
    });
    menu.append(toggle);
    th.append(menu);
}

// Each row carries the columns version range its definition is written in - a row without one
// is written in every version - and whether a page without a login may show it. Sections left with
// nothing to show go too, as does a composite whose cell a page without a login wouldn't draw
/** @type {{version: (number|string|null), anonymousOnly: boolean}} */
const descriptionFilters = {version: null, anonymousOnly: false};

function descriptionRowPassesFilters(row) {
    const {version, anonymousOnly} = descriptionFilters;
    const minVersion = parseInt(row.attr("data-min-cv"));
    const maxVersion = parseInt(row.attr("data-max-cv"));
    const inVersion = version === "all" || ((isNaN(minVersion) || version >= minVersion) &&
                                            (isNaN(maxVersion) || version <= maxVersion));
    return inVersion && (!anonymousOnly || row.attr("data-anonymous") === "true");
}

// A section is shown from its rows' filter state, not jQuery's :visible - a row in a section the
// last filter hid is never :visible, so the section would stay hidden under every later filter
function applyDescriptionFilters() {
    const {version, anonymousOnly} = descriptionFilters;
    $(".annotation-columns-version-note").toggle(version === "all");
    $(".composite-section, .annotation-level-card").each(function() {
        const section = $(this);
        let anyRowShown = false;
        section.find(".annotation-row").each(function() {
            const row = $(this);
            const shown = descriptionRowPassesFilters(row);
            row.toggle(shown);
            anyRowShown = anyRowShown || shown;
        });
        const hiddenComposite = anonymousOnly && section.attr("data-anonymous") === "false";
        section.toggle(!hiddenComposite && anyRowShown);
    });
    $(".columns-version-toggle .btn").removeClass("active").filter(function() {
        return $(this).data("columnsVersion") === version;
    }).addClass("active");
    $(".anonymous-toggle .btn").removeClass("active").filter(function() {
        return $(this).data("anonymousOnly") === anonymousOnly;
    }).addClass("active");
}

function initAnnotationDescriptions(exampleExtra, latestColumnsVersion, anonymousOnly) {
    $("table.composite-example").each(function() {
        setupExampleCell($(this), exampleExtra);
    });
    $(".columns-version-toggle .btn").on("click", function() {
        descriptionFilters.version = $(this).data("columnsVersion");
        applyDescriptionFilters();
    });
    $(".anonymous-toggle .btn").on("click", function() {
        descriptionFilters.anonymousOnly = $(this).data("anonymousOnly");
        applyDescriptionFilters();
    });
    $(".licence-toggle").on("click", function() {
        $(this).toggleClass("active", $(".annotation-descriptions").toggleClass("show-licences").hasClass("show-licences"));
    });
    descriptionFilters.version = latestColumnsVersion;
    descriptionFilters.anonymousOnly = anonymousOnly;
    applyDescriptionFilters();
}
