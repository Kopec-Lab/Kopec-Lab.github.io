---
layout: page
permalink: /repositories/
title: code
description: Open-source scientific Python tools, force-field parameters, and AI-for-science templates developed by our group.
nav: true
nav_order: 6
---

<p class="mb-4">
  All lab repositories are hosted under the
  <a href="https://github.com/{{ site.data.repositories.github_org }}" target="_blank" rel="noopener">
    <i class="fa-brands fa-github"></i> github.com/{{ site.data.repositories.github_org }}
  </a>
  organization, alongside collaborative parameter releases with partner groups.
</p>

<div class="row row-cols-1 row-cols-md-2">
  {% for repo in site.data.repositories.repos %}
    <div class="col mb-4">
      <div class="card h-100 hoverable">
        <div class="card-body d-flex flex-column">
          <h3 class="card-title h5 mb-2">
            <a href="{{ repo.url }}" target="_blank" rel="noopener" style="text-decoration: none;">
              <i class="fa-brands fa-github mr-1"></i><code>{{ repo.name }}</code>
            </a>
          </h3>
          <p class="card-text flex-grow-1">{{ repo.description }}</p>
          <div class="mt-2">
            {% for tag in repo.tags %}
              <span class="badge badge-light border mr-1">{{ tag }}</span>
            {% endfor %}
          </div>
          <div class="mt-3 pt-2 border-top d-flex justify-content-between align-items-center" style="font-size: 0.9rem;">
            <a href="{{ repo.url }}" target="_blank" rel="noopener">View on GitHub &rarr;</a>
            {% if repo.extra_url %}
              <a href="{{ repo.extra_url | relative_url }}">{{ repo.extra_label }} &rarr;</a>
            {% endif %}
          </div>
        </div>
      </div>
    </div>
  {% endfor %}
</div>
