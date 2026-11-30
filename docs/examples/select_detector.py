"""Read one detector from the getting-started acquisition."""

from FCSBridge import FCSFile

with FCSFile(path="simulation.fcs") as acquisition:
    print(acquisition.summary.event_count)
    print([channel.name for channel in acquisition.channels])
    selected = acquisition.read(channels=["FL1-A"])

print(selected.events[:, 0])
