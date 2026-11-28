# Explore the adhesion simulator

The simulator compares a schistosome adhesion model with a canonical metazoan reference. Follow a selected candidate and its highlighted path to explore how recruitment, mechanical loading, and actin coupling affect the modelled trajectories.

## Run a comparison

1. In [Interactive hypothesis](https://schistoadhesomeatlas.streamlit.app/?view=Interactive%20hypothesis), select a family and candidate. Choose **Simulate candidate and highlighted path**.
2. Select a species context and adjust the parameters you want to compare. Change one setting at a time and keep the seed fixed to compare scenarios under repeatable conditions.
3. Choose **Run matrix simulation**. Use **Play assembly**, the timeline, or the site selector to inspect how the local integrin–talin–vinculin matrix and downstream states change over time.

The model follows membrane-proximal signalling, the force-transmitting membrane–actin clutch, and actin regulation. Use **Layered assembly modules and parameters** to configure the kindlin–ILK–PINCH–parvin scaffold and the SmVKR1-linked branch. Open **Mechanism literature and library candidates** for the studies and candidate proteins behind each rule.

## Save a comparison

- **Download reproducible run · JSON** saves the seed, parameters, selected candidate and path, active rules, and trajectories.
- **Download trajectories · CSV** saves timestep summaries for plotting and comparison.

The simulator uses dimensionless parameters to compare modelled scenarios. Its outputs are hypotheses for experimental follow-up.
