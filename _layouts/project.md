---
# One project page (a file in _projects/). Content is the file's Markdown body.
layout: default
---
{%- include multi_lng/get-lng-by-url.liquid -%}
{%- assign lng = get_lng -%}
{%- assign project_data = site.data.content.projects[lng].page_data -%}
{%- assign prj_category = project_data.category | where: "type", page.category | first -%}
{%- include multi_lng/get-page-by-layout.liquid layout = 'projects' -%}
{%- assign projects_url = site.baseurl | append: layout_page_obj.url -%}

<div class="multipurpose-container post-container project-page">
  <div class="post-title">{{ page.title }}</div>
  <div class="project-page-meta">
    <span><i class="fa fa-calendar fa-fw" aria-hidden="true"></i>&nbsp;{{ page.date | date: site.data.lang[lng].date.long }}</span>
    {%- if prj_category %}<span class="category">#{{ prj_category.title }}</span>{% endif %}
    {%- if page.status %}<span class="project-status">{{ page.status }}</span>{% endif %}
  </div>
  {%- if page.excerpt %}<p class="project-page-excerpt">{{ page.excerpt }}</p>{% endif %}
  <hr/>
  <div class="markdown-style">
    {{ content }}
  </div>
</div>

<div class="multipurpose-container post-footer">
  <a href="{{ projects_url }}">← All projects</a>
</div>
