"""Write simulated detector measurements and read the event table back."""

import pandas as pd
from FCSBridge import read_fcs, write_fcs

events = pd.DataFrame({"FSC-A": [240, 310], "FL1-A": [15, 42]})
write_fcs(path="simulation.fcs", data=events)
sample = read_fcs(path="simulation.fcs")
print(sample.to_dataframe())
