First-Passage Detection in Exclusion Processes and Interacting Quantum Spin Chains
Mohamed SACHA

SC11: charge-resolved transport and optimized four-preparation experiment (S20).

This public subset contains the exact rational matrices, preparation responses,
minimax certificate, exact binomial design, refined thermal constants, circuit
generator and four-preparation acquisition tools. The complete scientific
submission contains SC1-SC11, including additional numerical results.

Reproduction (Python; dependencies in requirements.txt):
python sector.py
python design_max.py
python thermal_refined.py
python circuit_check.py
python test_four_preparation_acquisition.py

The circuit checker regenerates and independently simulates all 280 OpenQASM
circuits and writes circuit-register.csv. All published receiver predictions
are ideal circuit calculations. The acquisition tests use synthetic records.
The thermal coefficients refer to the biased product reference (beta=0).
A uniform numerical positive-temperature certification is a separate task.

The four-preparation design applies to the specified receiver (site 2, depth 9)
and the class of input-independent permutations. With independently calibrated
conditional gap retention >=0.9, absolute score bias <=0.002 and missing-outcome
probability <=0.001, the prospective binomial test uses 1805 attempts and rejects
at no more than 794 positive scores, counting missing outcomes as positive.

python four_preparation_acquisition.py freeze assignments.csv plan.json
python four_preparation_acquisition.py analyze assignments.csv plan.json raw.csv --plan-sha256 DIGEST

Keep future assignments concealed from the device and retain every attempted
shot. The required CSV columns are attempt,preparation,circuit_sha256,accepted,
bits_q0_to_q7. Record the independent calibration, backend mapping, compiled
circuit identifiers and measurement registers. The digest commits to the logical
schedule, not the physical execution. No hardware validation is asserted.
