function launchpadApiBase() {
  let p = window.location.pathname.replace(/\/+$/, "");
  if (p.endsWith("/index.html")) p = p.slice(0, -"/index.html".length);
  const i = p.lastIndexOf("/launchpad");
  return i >= 0 ? p.slice(0, i + "/launchpad".length) + "/api" : "/launchpad/api";
}

const state = {
  recipes: [],
  recipeId: "",
  schema: null,
  describe: null,
  params: {},
};

function byId(id) {
  return document.getElementById(id);
}

function recipeRank(recipe) {
  const sourceRank = { multiomics: 0, recipes: 1, star: 2, chromap: 3 };
  return [
    recipe.default_visible ? 0 : 1,
    sourceRank[recipe.source] ?? 9,
    recipe.id,
  ].join("|");
}

async function fetchJson(url, options) {
  const response = await fetch(url, options);
  const data = await response.json();
  if (!response.ok) throw new Error(data.message || response.statusText);
  return data;
}

async function loadRecipes() {
  const api = launchpadApiBase();
  const includeComponents = byId("component-toggle").checked ? "1" : "0";
  const data = await fetchJson(`${api}/recipes?include_components=${includeComponents}`);
  state.recipes = (data.recipes || []).sort((a, b) => recipeRank(a).localeCompare(recipeRank(b)));
  const select = byId("recipe-select");
  select.innerHTML = "";
  for (const recipe of state.recipes) {
    const option = document.createElement("option");
    option.value = recipe.id;
    option.textContent = `${recipe.title} (${recipe.id})`;
    select.appendChild(option);
  }
  if (state.recipes.length) {
    const current = state.recipes.find((r) => r.id === state.recipeId);
    state.recipeId = current ? current.id : state.recipes[0].id;
    select.value = state.recipeId;
    await loadRecipe();
  }
}

function defaultValue(param) {
  if (param.default !== null && param.default !== undefined) return param.default;
  if (param.type === "bool") return false;
  return "";
}

function collectParams() {
  const out = {};
  for (const param of state.schema?.parameters || []) {
    const el = byId(`param-${param.name}`);
    if (!el) continue;
    if (param.type === "bool") {
      out[param.name] = el.checked;
    } else if (param.type === "int") {
      out[param.name] = el.value === "" ? "" : Number.parseInt(el.value, 10);
    } else if (param.type === "float") {
      out[param.name] = el.value === "" ? "" : Number.parseFloat(el.value);
    } else {
      out[param.name] = el.value;
    }
  }
  return out;
}

function renderInput(param) {
  const value = defaultValue(param);
  if (param.type === "bool") {
    const input = document.createElement("input");
    input.type = "checkbox";
    input.id = `param-${param.name}`;
    input.checked = !!value;
    return input;
  }
  if (param.type === "enum") {
    const select = document.createElement("select");
    select.id = `param-${param.name}`;
    for (const choice of param.choices || []) {
      const option = document.createElement("option");
      option.value = choice;
      option.textContent = choice;
      select.appendChild(option);
    }
    select.value = value || (param.choices || [])[0] || "";
    return select;
  }
  const input = document.createElement("input");
  input.id = `param-${param.name}`;
  input.type = ["int", "float"].includes(param.type) ? "number" : "text";
  if (param.type === "float") input.step = "any";
  if (param.min_value !== null && param.min_value !== undefined) input.min = param.min_value;
  if (param.max_value !== null && param.max_value !== undefined) input.max = param.max_value;
  input.value = Array.isArray(value) ? value.join(",") : value;
  input.placeholder = (param.description || "").slice(0, 96);
  return input;
}

function renderForm() {
  const root = byId("parameter-groups");
  root.innerHTML = "";
  const paramsByName = Object.fromEntries((state.schema.parameters || []).map((p) => [p.name, p]));
  const groups = state.schema.parameter_groups?.length
    ? state.schema.parameter_groups
    : [{ name: "parameters", title: "Parameters", parameters: state.schema.parameters.map((p) => p.name) }];
  for (const group of groups) {
    const fieldset = document.createElement("fieldset");
    fieldset.className = "param-group";
    const legend = document.createElement("legend");
    legend.textContent = group.title || group.name;
    fieldset.appendChild(legend);
    for (const name of group.parameters || []) {
      const param = paramsByName[name];
      if (!param) continue;
      const row = document.createElement("div");
      row.className = "field";
      const label = document.createElement("label");
      label.title = param.description || "";
      const labelText = document.createElement("span");
      labelText.className = "label-text";
      const code = document.createElement("code");
      code.textContent = param.cli_flag || param.name;
      labelText.appendChild(code);
      if (param.required) {
        const req = document.createElement("span");
        req.className = "req";
        req.textContent = " *";
        labelText.appendChild(req);
      }
      label.appendChild(labelText);
      label.appendChild(renderInput(param));
      row.appendChild(label);
      fieldset.appendChild(row);
    }
    root.appendChild(fieldset);
  }
}

function showOutput(data, commandText = "") {
  byId("output-panel").hidden = false;
  byId("http-error").textContent = "";
  byId("result-json").textContent = JSON.stringify(data, null, 2);
  byId("cmd-block").textContent = commandText;
}

function showError(error) {
  byId("output-panel").hidden = false;
  byId("http-error").textContent = error.message || String(error);
  byId("result-json").textContent = "";
  byId("cmd-block").textContent = "";
}

async function loadRecipe() {
  const api = launchpadApiBase();
  const id = state.recipeId;
  try {
    const [schema, describe] = await Promise.all([
      fetchJson(`${api}/recipes/${encodeURIComponent(id)}/schema`),
      fetchJson(`${api}/recipes/${encodeURIComponent(id)}/describe`),
    ]);
    state.schema = schema;
    state.describe = describe;
    byId("main-grid").hidden = false;
    byId("output-panel").hidden = true;
    byId("recipe-meta").innerHTML = `<strong>${describe.title}</strong><span><code>${describe.source}:${describe.local_id}</code></span><span>${describe.runtime_class}</span>`;
    byId("help-title").textContent = describe.title;
    byId("help-summary").textContent = describe.summary || describe.purpose || "";
    byId("source-id").textContent = describe.id;
    byId("source-repo").textContent = describe.source_metadata?.repo_root || "";
    renderForm();
  } catch (error) {
    showError(error);
  }
}

async function doPreflight() {
  const api = launchpadApiBase();
  const data = await fetchJson(`${api}/recipes/${encodeURIComponent(state.recipeId)}/preflight`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ params: collectParams(), check_paths: false }),
  });
  showOutput(data);
}

async function doRender() {
  const api = launchpadApiBase();
  const data = await fetchJson(`${api}/recipes/${encodeURIComponent(state.recipeId)}/render`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ params: collectParams() }),
  });
  showOutput(data, data.shell_preview || "");
}

async function doManifest() {
  const api = launchpadApiBase();
  const data = await fetchJson(`${api}/recipes/${encodeURIComponent(state.recipeId)}/manifest`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ params: collectParams(), execution_status: "dry_run" }),
  });
  showOutput(data, data.manifest?.render?.shell_preview || "");
}

document.addEventListener("DOMContentLoaded", async () => {
  byId("recipe-select").addEventListener("change", async (event) => {
    state.recipeId = event.target.value;
    await loadRecipe();
  });
  byId("component-toggle").addEventListener("change", loadRecipes);
  byId("validate-btn").addEventListener("click", () => doPreflight().catch(showError));
  byId("render-btn").addEventListener("click", () => doRender().catch(showError));
  byId("manifest-btn").addEventListener("click", () => doManifest().catch(showError));
  await loadRecipes();
});
