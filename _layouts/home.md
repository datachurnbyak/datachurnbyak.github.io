---
# Mr. Green Jekyll Theme - v1.0.1 (https://github.com/MrGreensWorkshop/MrGreen-JekyllTheme)
# Copyright (c) 2022 Mr. Green's Workshop https://www.MrGreensWorkshop.com
# Licensed under MIT
# Portfolio homepage: hero, intro, focus areas, featured projects, latest posts.
# Content lives in the front matter of /index.md.

layout: default
# main page (index.html)
---
{%- include multi_lng/get-pages-by-lng.liquid pages = site.posts -%}
{%- comment -%} keep the posts: later includes overwrite lng_pages {%- endcomment -%}
{%- assign home_posts = lng_pages -%}
{%- assign hero = page.hero -%}

<div class="multipurpose-container portfolio-hero">
  {%- if hero.photo %}
  <img class="portfolio-hero-photo" src="{{ site.baseurl }}{{ hero.photo }}" alt="{{ hero.name }}">
  {%- endif %}
  <div class="portfolio-hero-text">
    <h1>{{ hero.name | default: site.data.owner.name }}</h1>
    {%- if hero.role %}<p class="portfolio-hero-role">{{ hero.role }}</p>{% endif %}
    {%- if hero.tagline %}<p class="portfolio-hero-tagline">{{ hero.tagline }}</p>{% endif %}
    {%- if hero.buttons %}
    <div class="portfolio-hero-buttons">
      {%- for b in hero.buttons %}
      {%- assign b_url = b.url -%}
      {%- assign b_first = b.url | slice: 0 -%}
      {%- if b_first == '/' -%}{%- assign b_url = site.baseurl | append: b.url -%}{%- endif %}
      <a href="{{ b_url }}" class="portfolio-btn{% if forloop.first %} portfolio-btn-primary{% endif %}">
        {%- if b.icon %}<i class="{{ b.icon }} fa-fw" aria-hidden="true"></i> {% endif -%}{{ b.text }}</a>
      {%- endfor %}
    </div>
    {%- endif %}
  </div>
</div>

<div class="multipurpose-container portfolio-intro">
  <div class="home-intro-text">
    {{ content }}
  </div>
  {%- if page.focus_areas %}
  <ul class="portfolio-focus">
    {%- for area in page.focus_areas %}
    <li>{{ area }}</li>
    {%- endfor %}
  </ul>
  {%- endif %}
</div>

{%- assign project_data = site.data.content.projects[lng].page_data -%}
{%- assign featured = project_data.list | where: "featured", true -%}
{%- if featured.size > 0 %}
{%- include multi_lng/get-page-by-layout.liquid layout = 'projects' -%}
{%- assign projects_url = site.baseurl | append: layout_page_obj.url -%}
<div class="multipurpose-container portfolio-featured">
  <h1>{{ page.featured_title | default: "Featured projects" }}</h1>
  <div class="portfolio-cards">
    {%- for prj in featured %}
    {%- include default/img/get-img-path.liquid img_name=prj.img layout='projects' absolute=false %}
    <a class="portfolio-card" href="{{ projects_url }}#{{ prj.type }}">
      {%- if prj.img %}
      <div class="portfolio-card-img"><img src="{{ get_img_path_out }}" alt="{{ prj.img_title | default: prj.project_name }}"></div>
      {%- endif %}
      <div class="portfolio-card-body">
        <h2>{{ prj.project_name }}</h2>
        <p>{{ prj.project_excerpt | strip_html | truncatewords: 30 }}</p>
      </div>
    </a>
    {%- endfor %}
  </div>
  <a class="portfolio-more" href="{{ projects_url }}">{{ page.featured_more | default: "All projects →" }}</a>
</div>
{%- endif %}

{%- if home_posts.size > 0 and site.data.conf.others.home.new_posts %}
<div class="multipurpose-container new-posts-container">
  <h1>{{ site.data.lang[lng].home.new_posts_title }}</h1>
  <ul class="new-posts">
  {%- for _post in home_posts limit: site.data.conf.others.home.new_posts_count_limit -%}
    <li>
      {%- assign page_title = _post.title -%}
      {%- include util/auto-content-post-title-rename.liquid title = page_title -%}
      <a href="{{ site.baseurl }}{{ _post.url }}">{{ page_title }}
        <span>{{ _post.date | date_to_string | date: site.data.lang[lng].date.long }}</span>
      </a>
    </li>
  {% endfor -%}
    <li>
      {%- include multi_lng/get-page-by-layout.liquid layout = 'post-list' -%}
      <a href="{{ site.baseurl }}{{ layout_page_obj.url }}">{{ site.data.lang[lng].home.new_posts_show_more_button }}</a>
    </li>
  </ul>
</div>
{% endif -%}
