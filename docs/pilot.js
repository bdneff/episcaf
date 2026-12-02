// Private endpoints always belong to the site that served this page.
async function pilotRequest(path, options = {}) {
  const response = await fetch("/pilot/" + path, {
    ...options, mode: "same-origin", credentials: "same-origin", redirect: "error", cache: "no-store"
  });
  if (!response.ok) {
    const body = await response.json().catch(() => ({}));
    let detail = body && body.detail;
    if (Array.isArray(detail)) {
      // FastAPI request-body validation errors arrive as a list of {loc, msg}; flatten to a
      // readable "field: message" so the tester (and the logs) see the real reason, not a generic one.
      detail = detail.map(e => {
        const field = Array.isArray(e.loc) ? e.loc[e.loc.length - 1] : "";
        return (field ? field + ": " : "") + (e.msg || "invalid value");
      }).join("; ");
    }
    throw new Error(typeof detail === "string" && detail
      ? detail : "The pilot request failed (HTTP " + response.status + ").");
  }
  return response;
}

// Both pages sign in on the current origin. Results also refreshes the run list.
function pilotSession(onRuns, onSignedOut) {
  const form = document.getElementById("signin");
  const signout = document.getElementById("signout");
  const message = document.getElementById("authmsg");
  let revision = 0;
  function signedOut(text) {
    form.hidden = false;
    signout.hidden = true;
    message.textContent = text;
    onSignedOut();
  }
  async function refresh() {
    const current = ++revision;
    try {
      const runs = await (await pilotRequest("runs")).json();
      if (current !== revision) return;
      form.hidden = true;
      signout.hidden = false;
      message.textContent = "";
      await onRuns(runs);
    } catch (error) {
      if (current === revision) signedOut(error.message);
    }
  }
  form.onsubmit = async event => {
    event.preventDefault();
    const input = document.getElementById("token");
    const token = input.value.trim();
    input.value = "";
    try {
      await pilotRequest("session", {method:"POST", headers:{Authorization:"Bearer " + token}});
      await refresh();
    } catch (error) { signedOut(error.message); }
  };
  signout.onclick = async () => {
    try {
      await pilotRequest("session", {method:"DELETE"});
      ++revision;
      signedOut("Signed out.");
    } catch (error) { message.textContent = error.message; }
  };
  return refresh;
}
