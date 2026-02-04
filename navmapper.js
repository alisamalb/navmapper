function loadSeqs(alignmentFasta) {
    const sequences = [];
    const entries = alignmentFasta.split(">").slice(1);

    for (const entry of entries) {
        const lines = entry.trim().split("\n");
        const header = lines[0];
        const sequence = lines.slice(1).join("");

        const [name, number] = header.split("-");

        sequences.push({
            name: name,
            number: number,
            sequence: sequence,
        });
    }

    return sequences;
}

function findResidue(seqs, protein, isoform, residue, resnum) {
    let referenceSeq = null;

    for (const seq of seqs) {
        if (seq.name === protein && seq.number === isoform) {
            referenceSeq = seq;
            break;
        }
    }

    if (!referenceSeq) {
        throw new Error("Reference sequence not found.");
    }

    let ungappedPosition = 0;
    let alignmentPosition = null;

    for (let i = 0; i < referenceSeq.sequence.length; i++) {
        const aa = referenceSeq.sequence[i];

        if (aa !== "-") {
            ungappedPosition += 1;
        }

        if (ungappedPosition === resnum) {
            if (aa !== residue) {
                throw new Error(
                    `Expected residue '${residue}' at position ${resnum}, found '${aa}'.`
                );
            }
            alignmentPosition = i;
            break;
        }
    }

    if (alignmentPosition === null) {
        throw new Error("Residue position not found in alignment.");
    }

    let output = "";

    for (const seq of seqs) {
        const name = `${seq.name}-${seq.number}`;
        const alignedResidue = seq.sequence[alignmentPosition];

        const gapsBefore = seq.sequence
            .slice(0, alignmentPosition)
            .split("")
            .filter((c) => c === "-").length;

        const ungappedResnum = alignmentPosition - gapsBefore + 1;
        const context = seq.sequence.slice(
            alignmentPosition - 1,
            alignmentPosition + 2
        );

        output += `${name}\n`;
        output += `${alignedResidue}${ungappedResnum} in sequence ${context}\n`;
        output += `---\n`;
    }

    return output;
}

document.getElementById("runBtn").addEventListener("click", () => {
    const fileInput = document.getElementById("alignmentFile");
    const outputEl = document.getElementById("output");

    if (!fileInput.files.length) {
        outputEl.textContent = "Please upload an alignment FASTA file.";
        return;
    }

    const protein = document.getElementById("protein").value;
    const isoform = document.getElementById("isoform").value;
    const residue = document.getElementById("residue").value;
    const resnum = parseInt(document.getElementById("resnum").value, 10);

    const reader = new FileReader();
    reader.onload = () => {
        try {
            const alignment = reader.result;
            const seqs = loadSeqs(alignment);
            const result = findResidue(
                seqs,
                protein,
                isoform,
                residue,
                resnum
            );
            outputEl.textContent = result;
        } catch (err) {
            outputEl.textContent = `Error: ${err.message}`;
        }
    };

    reader.readAsText(fileInput.files[0]);
});
