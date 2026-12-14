"""Sphinx configuration for the FCSBridge API and executable examples."""

from martinpdes_docs import configure

globals().update(
    configure(
        project="FCSBridge",
        package="FCSBridge",
        repository="MartinPdeS/FCSBridge",
        include_gallery=False,
        html_theme_options={"logo": {"image_dark": "../images/logo-dark.svg"}, "check_switcher": False},
        version="auto",
        logo="../images/logo-light.svg",
        logo_text="",
        logo_alt_text="FCSBridge",
        html_css_files=["branding.css"],
        favicon="_static/favicon.png",
    )
)
