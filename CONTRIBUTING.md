# Fixing a mistake

## No Git needed

Post in the class Teams group (or open an Issue on GitHub with the "Error or inconsistency" form) and include:

- the volume and version, e.g. "Volume I v1.3"
- the page, chapter, question or figure number
- what is wrong and what it should be, with the lecture page or HW/PYQ number that shows it

A maintainer will make the change.

## If you use Git

1. Make a branch and edit the LaTeX file (`latex/volume-*/chapters/...`) or the figure script.
2. Rebuild (see [latex/README.md](latex/README.md)) and look at the pages you changed.
3. Check signs, units and numbers against the lecture notes or the original question.
4. Open a pull request into `main` and fill in the checklist. For anything beyond a typo, ask someone who knows the topic to check it too.

Don't attach the original course files (lecture notes, transcripts, homework, papers) to issues, pull requests or commits. If you used AI to help, say so and check its output.
