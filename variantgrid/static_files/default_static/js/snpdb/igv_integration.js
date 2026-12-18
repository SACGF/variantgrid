// @ts-check
// snpdb/templates/snpdb/settings/igv_integration.html
/* global userDataPath */

// The prefix rows as they are on screen, in the shape igv.js is given the saved ones. A row ticked for deletion,
// or with a side still empty, isn't applied
function igvIntegrationReplaceDict(form) {
    const replaceDict = {};
    form.find("tr.user-data-prefix").each(function() {
        const row = $(this);
        const prefix = String(row.find("input[name$='-prefix']").val()).trim();
        const replacement = String(row.find("input[name$='-replacement']").val()).trim();
        const deleted = row.find("input[name$='-DELETE']").is(":checked");
        if (prefix && replacement && !deleted) {
            replaceDict[prefix] = replacement;
        }
    });
    return replaceDict;
}

// What userDataPath makes of a server path, said in words when no prefix applies
function igvIntegrationShowUserPath(cell, replaceDict, serverPath) {
    const userPath = userDataPath(replaceDict, serverPath);
    const unchanged = userPath === serverPath;
    cell.text(unchanged ? "No prefix matches - sent as it is" : userPath).toggleClass("text-muted", unchanged);
}

// options: {exampleFilePaths: server paths of the user's own BAMs/CRAMs}
function initIgvIntegration(options) {
    const form = $("#igv-integration-form");
    const exampleRows = $("#igv-path-preview tbody");
    const tryInput = $("#igv-path-try");
    const tryResult = $("#igv-path-try-result");

    for (const serverPath of options.exampleFilePaths) {
        const row = $("<tr>").data("serverPath", serverPath);
        row.append($("<td>", {class: "text-monospace text-break", text: serverPath}));
        row.append($("<td>", {class: "text-monospace text-break"}));
        exampleRows.append(row);
    }

    function showPreview() {
        const replaceDict = igvIntegrationReplaceDict(form);
        exampleRows.find("tr").each(function() {
            igvIntegrationShowUserPath($(this).find("td").last(), replaceDict, $(this).data("serverPath"));
        });
        const tryPath = String(tryInput.val()).trim();
        if (tryPath) {
            igvIntegrationShowUserPath(tryResult, replaceDict, tryPath);
        } else {
            tryResult.text("");
        }
    }

    form.on("input change", showPreview);
    tryInput.on("input", showPreview);
    showPreview();
}
