# FISOC website

GitHub Pages builds the site from this folder on the `devel` branch.

**Add an article:** copy `_drafts/article-template.md` to
`_posts/YYYY-MM-DD-short-title.md`, edit it, commit and push. The date in the file
name is the article's date; articles dated in the future are not shown.

**Add a project:** copy one of the files in `_projects/` and edit it. The `title`
and `summary` at the top appear on the Projects page, sorted by `order`; the rest
is the project's own page.

**Add media:** put images in `assets/images/` and other files in `assets/files/`.
The template shows how to include them. Host large videos elsewhere and embed them,
because everything committed here stays in the git history.

**Add a page:** create a `.md` file like `about.md` and list it under
`header_pages` in `_config.yml`.
