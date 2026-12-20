// The script of report.html. It shows the numbers and plots of the group
// that the address names (#view-3), sorts the table of groups by a column
// and filters it by name. Without it the page shows all reads.
"use strict";
(function () {
  var view = document.getElementById("view");
  var table = document.getElementById("groups");
  var allReads = view.innerHTML;
  var current = "0";

  function mark(index) {
    if (!table) {
      return;
    }
    Array.prototype.forEach.call(table.tBodies[0].rows, function (row) {
      if (row.getAttribute("data-view") === index) {
        row.setAttribute("aria-current", "true");
      } else {
        row.removeAttribute("aria-current");
      }
    });
  }

  function show(hash, focus) {
    var match = /^#view-([0-9]+)$/.exec(hash);
    var index = match ? match[1] : "0";
    var template = document.getElementById("template-" + index);
    if (index !== "0" && !template) {
      index = "0";
    }
    if (index !== current) {
      if (index === "0") {
        view.innerHTML = allReads;
      } else {
        view.replaceChildren(template.content.cloneNode(true));
      }
      current = index;
      if (focus) {
        var heading = view.querySelector("h2");
        if (heading) {
          heading.focus();
        }
      }
    }
    mark(index);
  }

  window.addEventListener("hashchange", function () {
    show(location.hash, true);
  });
  show(location.hash, false);

  if (!table) {
    return;
  }
  var body = table.tBodies[0];
  // The first row, all reads, stays on top.
  var first = body.rows[0];
  var rows = Array.prototype.slice.call(body.rows, 1);

  var headers = Array.prototype.slice.call(table.tHead.rows[0].cells);
  headers.forEach(function (header, column) {
    var button = header.querySelector("button");
    button.addEventListener("click", function () {
      var number = header.getAttribute("data-type") === "number";
      var before = header.getAttribute("aria-sort");
      // Numbers first from the largest, names from the start of the
      // alphabet; a second click turns the order round.
      var ascending = before ? before !== "ascending" : !number;
      headers.forEach(function (other) {
        other.removeAttribute("aria-sort");
      });
      header.setAttribute("aria-sort", ascending ? "ascending" : "descending");
      var key = function (row) {
        var cell = row.cells[column];
        return number ? cell.getAttribute("data-value") : row.getAttribute("data-name");
      };
      rows.sort(function (a, b) {
        var x = key(a);
        var y = key(b);
        // Cells without a value go last either way.
        if (x === "" || y === "") {
          return (x === "") - (y === "");
        }
        // Names with numbers in them in the order of the numbers: 2 before 10.
        var order = number ? Number(x) - Number(y) : x.localeCompare(y, undefined, { numeric: true });
        return ascending ? order : -order;
      });
      body.replaceChildren.apply(body, [first].concat(rows));
    });
  });

  var filterRow = document.getElementById("filter-row");
  var filter = document.getElementById("filter");
  filterRow.removeAttribute("hidden");
  filter.addEventListener("input", function () {
    var text = filter.value.trim().toLowerCase();
    rows.forEach(function (row) {
      row.hidden = text !== "" && row.getAttribute("data-name").toLowerCase().indexOf(text) === -1;
    });
  });
})();
