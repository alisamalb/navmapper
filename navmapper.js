// NavMapper: maps residues across aligned Nav channel isoforms and the two
// bacterial channels (NavAb, NavMs), each stored as four repeats.
// Mirrors navmapper.py. The bundled alignments live in alignments.js.

const BACT_KEYS = new Set(["navab", "navms"]);
const DOMAINS = ["I", "II", "III", "IV"];
const REPEATS = DOMAINS.length;
const HUMAN = {
    "nav1.1": "SCN1A", "nav1.2": "SCN2A", "nav1.3": "SCN3A", "nav1.4": "SCN4A",
    "nav1.5": "SCN5A", "nav1.6": "SCN8A", "nav1.7": "SCN9A", "nav1.8": "SCN10A",
    "nav1.9": "SCN11A",
};
const BACT_NAMES = { navab: "NavAb", navms: "NavMs" };

function loadSeqs(fasta) {
    const seqs = new Map();
    let name = null;
    for (const raw of fasta.split(/\r?\n/)) {
        const line = raw.trim();
        if (line.startsWith(">")) {
            name = line.slice(1);
            seqs.set(name, "");
        } else if (line && name !== null) {
            seqs.set(name, seqs.get(name) + line);
        }
    }
    return seqs;
}

const channelOf = (header) => header.slice(0, header.lastIndexOf("-"));
const isBacterial = (header) => BACT_KEYS.has(channelOf(header).toLowerCase());

function locate(seq, resnum, residue) {
    let ungapped = 0;
    for (let i = 0; i < seq.length; i++) {
        const aa = seq[i];
        if (aa !== "-") ungapped += 1;
        if (ungapped === resnum) {
            if (aa !== residue) {
                throw new Error(`Expected residue '${residue}' at position ${resnum}, found '${aa}' instead.`);
            }
            return i;
        }
    }
    throw new Error("Residue position not found in alignment.");
}

function ungappedNumber(seq, col) {
    let gaps = 0;
    for (let i = 0; i < col; i++) if (seq[i] === "-") gaps += 1;
    return col - gaps + 1;
}
const context = (seq, col) => seq.slice(Math.max(col - 1, 0), col + 2);

// Returns { mode, query, groups: Map(channel -> [...]), bacteria: Map(channel -> [...]) }
function mapResidue(seqs, protein, isoform, residue, resnum) {
    const key = protein.toLowerCase();

    if (BACT_KEYS.has(key)) {
        const channel = BACT_NAMES[key];
        const cols = [];
        for (let r = 1; r <= REPEATS; r++) {
            const seq = seqs.get(`${channel}-r${r}`);
            if (seq === undefined) throw new Error(`${channel} is not in this alignment.`);
            cols.push(locate(seq, resnum, residue));
        }
        const groups = new Map();
        for (const [name, seq] of seqs) {
            if (isBacterial(name)) continue;
            const loci = DOMAINS.map((dom, r) => {
                const aa = seq[cols[r]];
                return {
                    domain: dom,
                    aa: aa === "-" ? null : aa,
                    number: aa === "-" ? null : ungappedNumber(seq, cols[r]),
                    context: context(seq, cols[r]),
                };
            });
            const ch = channelOf(name);
            if (!groups.has(ch)) groups.set(ch, []);
            groups.get(ch).push({ name, loci });
        }
        return { mode: "bacterial", query: `${channel} ${residue}${resnum}`, groups, bacteria: new Map(), available: [] };
    }

    const refName = `${key}-${isoform}`;
    if (!seqs.has(refName)) throw new Error("Reference sequence not found.");
    const col = locate(seqs.get(refName), resnum, residue);

    const groups = new Map();
    const bacteria = new Map();
    for (const [name, seq] of seqs) {
        const aa = seq[col];
        if (isBacterial(name)) {
            if (aa === "-") continue;
            const ch = channelOf(name);
            if (!bacteria.has(ch)) bacteria.set(ch, []);
            bacteria.get(ch).push({
                repeat: Number(name.slice(name.lastIndexOf("-r") + 2)),
                aa,
                number: ungappedNumber(seq, col),
                context: context(seq, col),
            });
            continue;
        }
        const ch = channelOf(name);
        if (!groups.has(ch)) groups.set(ch, []);
        groups.get(ch).push({
            name,
            aa: aa === "-" ? null : aa,
            number: aa === "-" ? null : ungappedNumber(seq, col),
            context: context(seq, col),
        });
    }
    const available = ["NavAb", "NavMs"].filter((ch) => seqs.has(`${ch}-r1`));
    return { mode: "eukaryotic", query: `${refName} ${residue}${resnum}`, groups, bacteria, available };
}

// ---------- page ----------

const esc = (s) => String(s).replace(/[&<>"']/g, (c) =>
    ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

// One card per channel, one Bulma tab per isoform (or bacterial channel).
let cardCounter = 0;
function card(title, subtitle, tabs) {
    const id = `card-${++cardCounter}`;
    const items = tabs.map((t, i) =>
        `<li class="${i === 0 ? "is-active" : ""}" data-card="${id}" data-tab="${i}" role="tab"><a>${esc(t.label)}</a></li>`
    ).join("");
    const panels = tabs.map((t, i) =>
        `<div class="tab-panel" data-card="${id}" data-panel="${i}" role="tabpanel" ${i === 0 ? "" : "hidden"}>${t.html}</div>`
    ).join("");
    return `<div class="box result-card">
        <p class="result-title has-text-weight-semibold">${esc(title)} <span class="has-text-grey is-size-7">${esc(subtitle)}</span></p>
        <div class="tabs is-small is-boxed"><ul role="tablist">${items}</ul></div>
        ${panels}
    </div>`;
}

function lociHtml(loci) {
    return `<table class="table is-narrow is-fullwidth is-size-7"><tbody>${loci.map((l) => `
        <tr><th>Domain ${l.domain}</th><td>${l.aa === null
            ? "no aligned residue (gap)"
            : `<b>${esc(l.aa)}${l.number}</b> in sequence <code>${esc(l.context)}</code>`}</td></tr>`).join("")}
    </tbody></table>`;
}

function renderResult(res) {
    const out = [];
    out.push(`<p class="result-title">${esc(res.query)} <span class="help">(${res.mode === "bacterial"
        ? "bacterial query: 4 eukaryotic loci per isoform"
        : "eukaryotic query: homologues across all channels"})</span></p>`);

    for (const [ch, items] of res.groups) {
        const gene = HUMAN[ch] || "";
        if (res.mode === "bacterial") {
            out.push(card(ch.replace("nav", "Nav"), gene, items.map((it) => ({
                label: `Isoform ${it.name.slice(ch.length + 1)}`,
                html: lociHtml(it.loci),
            }))));
        } else {
            out.push(card(ch.replace("nav", "Nav"), gene, items.map((it) => ({
                label: `Isoform ${it.name.slice(ch.length + 1)}`,
                html: it.aa === null
                    ? "<p>no aligned residue (gap)</p>"
                    : `<p><b>${esc(it.aa)}${it.number}</b> in sequence <code>${esc(it.context)}</code></p>`,
            }))));
        }
    }

    if (res.mode === "eukaryotic") {
        const tabs = res.available.map((ch) => {
            const hits = res.bacteria.get(ch) || [];
            const html = hits.length === 0
                ? "<p>no aligned residue (gap in all four repeats)</p>"
                : hits.map((h) => `<p><b>${esc(h.aa)}${h.number}</b> in repeat ${h.repeat}
                    (numbered as in repeat 1) in sequence <code>${esc(h.context)}</code></p>`).join("");
            return { label: ch, html };
        });
        out.push(card("Bacterial channels", "NavAb / NavMs", tabs));
    }
    return out.join("\n");
}

function currentAlignment() {
    return window.NAVMAPPER_ALIGNMENTS[
        `${document.getElementById("matrix").value}|${document.getElementById("bacteria").value}`
    ];
}

function refreshIsoforms(seqs) {
    const protein = document.getElementById("protein").value;
    const sel = document.getElementById("isoform");
    const prev = sel.value;
    sel.innerHTML = "";
    const isos = [...seqs.keys()]
        .filter((n) => channelOf(n) === protein)
        .map((n) => n.slice(protein.length + 1));
    for (const iso of isos) sel.add(new Option(iso, iso));
    if (isos.includes(prev)) sel.value = prev;
    sel.disabled = isos.length === 0 || BACT_KEYS.has(protein.toLowerCase());
}

function run() {
    const outputEl = document.getElementById("output");
    try {
        const customFile = document.getElementById("customFile").files[0];
        const text = customFile ? null : currentAlignment();
        const build = (fasta) => {
            const seqs = loadSeqs(fasta);
            const protein = document.getElementById("protein").value;
            const isoform = document.getElementById("isoform").value;
            const residue = document.getElementById("residue").value.trim().toUpperCase();
            const resnum = parseInt(document.getElementById("resnum").value, 10);
            if (!/^[A-Z]$/.test(residue)) throw new Error("Residue must be a single letter.");
            if (!Number.isInteger(resnum) || resnum < 1) throw new Error("Residue number must be a positive integer.");
            refreshIsoforms(seqs);
            outputEl.innerHTML = renderResult(mapResidue(seqs, protein, isoform, residue, resnum));
        };
        if (customFile) {
            const reader = new FileReader();
            reader.onload = () => {
                try { build(reader.result); } catch (err) { outputEl.innerHTML = `<div class="notification is-danger is-light is-size-7">Error: ${esc(err.message)}</div>`; }
            };
            reader.readAsText(customFile);
        } else {
            build(text);
        }
    } catch (err) {
        outputEl.innerHTML = `<div class="notification is-danger is-light is-size-7">Error: ${esc(err.message)}</div>`;
    }
}

function setupPage() {
    const matrixSel = document.getElementById("matrix");
    const bactSel = document.getElementById("bacteria");
    const protSel = document.getElementById("protein");

    // Channel list: human subtypes then bacteria.
    for (const ch of Object.keys(HUMAN)) protSel.add(new Option(ch.replace("nav", "Nav"), ch));
    protSel.add(new Option("NavAb", "NavAb"));
    protSel.add(new Option("NavMs", "NavMs"));
    protSel.value = "nav1.2";

    refreshIsoforms(loadSeqs(currentAlignment()));
    document.getElementById("alignInfo").textContent =
        `Alignment: ${matrixSel.value}, ${bactSel.options[bactSel.selectedIndex].text}. ` +
        `Built into this page; change the options above to use another alignment.`;

    protSel.addEventListener("change", () => refreshIsoforms(loadSeqs(currentAlignment())));
    document.getElementById("runBtn").addEventListener("click", run);
    document.getElementById("output").addEventListener("click", (e) => {
        const tab = e.target.closest("li[data-tab]");
        if (!tab) return;
        const id = tab.dataset.card;
        document.querySelectorAll(`li[data-card="${id}"]`).forEach((li) => {
            li.classList.toggle("is-active", li === tab);
        });
        document.querySelectorAll(`div.tab-panel[data-card="${id}"]`).forEach((panel) => {
            panel.hidden = panel.dataset.panel !== tab.dataset.tab;
        });
    });
}

if (typeof document !== "undefined") setupPage();
if (typeof module !== "undefined") module.exports = { loadSeqs, mapResidue, locate };
