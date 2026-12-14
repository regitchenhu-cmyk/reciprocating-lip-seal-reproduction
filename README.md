# Reciprocating lip seal reproduction

This repository accompanies *Effect of intermittent inlet oil supply on film depletion in reciprocating lip seal contacts*. The reproduction package contains the Python scripts, transcribed published measurements, and prescribed inlet histories used for the film-thickness and transient transport calculations.

[Part C reproduction package (ZIP)](part-c-reproduction.zip)

## Run

Extract the archive and run the following commands from the extracted directory with Python 3.14.

```sh
python -m pip install -r requirements.txt
python -B reproduce.py --out results
```

The workflow generates six figures and the numerical results for three tables. The README inside the archive maps each result to its output file and documents the provenance of the published inputs.
