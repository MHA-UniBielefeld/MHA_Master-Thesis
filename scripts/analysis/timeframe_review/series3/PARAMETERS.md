# Artwork and manuscript utility settings

These scripts compose figures, inspect rendered pages or integrate existing artwork. They are not numerical data analyses.

`root`/`repo` locate the project; `out`/`dest` specify generated output directories; source image/PDF/PPTX paths identify supplied artwork. Image crop coordinates are expressed in source pixels; PDF page dimensions and text positions are generally in points (72 per inch). Plot widths/heights passed to ggplot are inches. Font paths refer to installed fonts and must be adapted on another operating system. Colours, line widths, text sizes and panel selections control presentation.

Preserve source image aspect ratio and the intended crop. A diagram or montage has no corresponding numerical plotting table unless a separately measured quantity is explicitly shown. Integration scripts may edit LaTeX files or overwrite figure assets. Render/review scripts require the associated PDF and rendering dependency. Run in a project working copy with original assets present; these scripts have not been converted into a general artwork application.
