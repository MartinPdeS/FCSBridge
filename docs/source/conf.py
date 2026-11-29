"""Sphinx configuration for the FCSBridge API and executable examples."""

from martinpdes_docs import configure

globals().update(
    configure(
        project="FCSBridge",
        package="FCSBridge",
        repository="MartinPdeS/FCSBridge",
        include_gallery=False,
        html_theme_options={"check_switcher": False},
        version="auto",
        logo="",
        favicon="",
    )
)

html_static_path = [path for path in html_static_path if path != "_static"]
