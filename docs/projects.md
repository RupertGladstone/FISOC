---
layout: page
title: Projects
permalink: /projects/
---

Projects that use FISOC, or are working towards it.

{% comment %} This list is made automatically from the files in _projects {% endcomment %}
{% assign projects = site.projects | sort: "order" %}
{% for project in projects %}
### [{{ project.title }}]({{ project.url | relative_url }})

{{ project.summary }}
{% endfor %}
