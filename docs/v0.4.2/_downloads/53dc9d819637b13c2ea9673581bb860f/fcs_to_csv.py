"""Export the simulation.fcs quickstart output with its channel metadata."""

from FCSBridge import read_csv, read_fcs, write_csv, write_fcs

sample = read_fcs(path="simulation.fcs")
write_csv(path="simulation.csv", data=sample, include_metadata=True)
restored = read_csv(path="simulation.csv", include_metadata=True)
write_fcs(path="restored.fcs", data=restored)
