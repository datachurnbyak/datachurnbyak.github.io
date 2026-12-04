---
# Mr. Green Jekyll Theme - v1.0.1 (https://github.com/MrGreensWorkshop/MrGreen-JekyllTheme)
# Copyright (c) 2022 Mr. Green's Workshop https://www.MrGreensWorkshop.com
# Licensed under MIT

layout: default
# projects page
---
{%- include multi_lng/get-lng-by-url.liquid -%}
{%- assign lng = get_lng -%}

{%- assign project_data = page.page_data | default: site.data.content.projects[lng].page_data -%}

{%- assign project_container_style = nil -%}
{%- if project_data.main.img -%}
  {%- capture project_container_style -%} style="background-image:url('{{ project_data.main.img }}');" {%- endcapture -%}
{%- elsif project_data.main.back_color %}
  {%- capture project_container_style -%} style="background-color:{{ project_data.main.back_color }};" {%- endcapture -%}
{%- endif %}

<div class="multipurpose-container project-heading-container" {{project_container_style}}>
{%- assign color_style = nil -%}
{%- if project_data.main.text_color -%}
  {%- capture color_style -%} style="color:{{ project_data.main.text_color }};" {%-endcapture-%}
{%- endif %}
  <h1 {{ color_style }}>{{ project_data.main.header | default: "Projects" }}</h1>
  <p {{ color_style }}>{{ project_data.main.info | default: "No data, check page_data in [language]/tabs/projects.md front matter or _data/content/projects/[language].yml" }}</p>
  <div class="multipurpose-button-wrapper">
  {% for category in project_data.category %}
    <a href="#{{ category.type }}" role="button" class="multipurpose-button project-buttons" style="background-color:{{ category.color }};">{{ category.title }}</a>
  {% endfor %}
  </div>
</div>

{%- comment -%} Projects come from the _projects/ collection: one Markdown file per project, each with its own page. {%- endcomment -%}
{%- assign all_projects = site.projects | sort: "order" -%}
{% for category in project_data.category -%}
  {%- capture first_category_id -%} id="{{ category.type }}" {%-endcapture-%}
  {%- assign cat_projects = all_projects | where: "category", category.type -%}
  {% for prj in cat_projects -%}
    <div class="multipurpose-container project-container" {{ first_category_id }}>
      {%-assign first_category_id=nil -%}
      <div class="row">
        {%- if prj.img %}
        <div class="col-md-3 project-img">
          <a href="{{ site.baseurl }}{{ prj.url }}"><img src="{{ site.baseurl }}{{ prj.img }}" alt="{{ prj.img_title | default: prj.title }}"></a>
        </div>
        {%- endif %}
        <div class="col-md-9 project-header">
          <h1><a href="{{ site.baseurl }}{{ prj.url }}">{{ prj.title }}</a></h1>
          <h4>{{ prj.excerpt }}</h4>
          <div class="meta-container">
            <p class="date"><i class="fa fa-calendar fa-fw" aria-hidden="true"></i>&nbsp;{{ prj.date | date: site.data.lang[lng].date.long }}</p>
            <p class="category">#{{ category.title }}</p>
            {%- if prj.status %}<p class="project-status">{{ prj.status }}</p>{% endif %}
          </div>
          <hr>
          <a class="project-more" href="{{ site.baseurl }}{{ prj.url }}">View project <i class="fa fa-angle-double-right" aria-hidden="true"></i></a>
        </div>
      </div>
    </div>
  {%- endfor %}
{%- endfor %}
