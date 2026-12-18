---
layout: post
title: AI Policy 2.0
date: 2026-12-21
---

As of 2026-12-05, MDAnalysis has an updated [AI Policy 2.0][] 🤖. The big change
is that with the new policy we are **allowing AI generated content in code and
documentation**. This policy applies to all repositories in the [MDAnalysis
organization][] unless a project defines its own explicit AI Policy.

The [AI Policy][AI Policy 2.0] document has the details. In this post we want
to highlight the philosophical and ethical underpinnings that emerged during
our discussions that led us to update our previous policy from one that
essentially did not allow any AI contributions to one that does.


## What we care about

MDAnalysis is a open source project that, despite having been able to attract
some grant [funding][], is largely [run by volunteers][team]. Thus, the *time*
someone can devote to working on MDAnalysis is very precious as it has to be
taken from a day job, from time with family or friends, or from hobbies.

The core of our [mission][] is to develop software in the computational
molecular sciences. First and foremost, scientific software must solve
well-defined, relevant problems in a field and it must be correct (or its
limitations must be well understood). Thousands of users rely on MDAnalysis so
we feel a responsibility to maintain our tools at a high level of quality,
which requires domain-specific *expertise*.

We found that modern AI tools in the hands of knowledgable developers can save
time that would otherwise be spent on "drudge work", find bugs more quickly
than most developers, and generate reasonable solutions to many problems,
especially if guided appropriately. Thus, allowing AI-generated content enables
the core development team and contributors to use these powerful tools and in
this way better leverage the time they can dedicate to the project.


## How AI undermines interactions with contributors

MDAnalysis has always tried to be a welcoming project to new contributors ---
we recognize (and remember) that everybody starts with limited understanding
and code that requires many revisions until it can be merged. We know that
everybody had to start somewhere and many on the team started with small
contributions that resulted in long discussions about small details. Thus,
there’s value for the whole project in teaching the next generation of
developers and investing substantial amount of time in such interactions.

An open source project like MDAnalysis must attract new developers, who may
then take on part of the maintenance and the decision making. Outreach
programs, such as [GSoC][], that structure contributor/mentor relationships, help
create new connections between new contributors and the established team. Even
more important, however, have been interactions between developers and
contributors over issues that were often relevant to the contributor --- e.g.,
a bug fix or an analysis method that someone needs for their PhD project or
adjustments that make our code work better in their workflow or visualization
tool. In the past, these interactions were ultimately evaluated by the quantity
of high-quality code that was produced in this interaction.

The speed with which current generative and agentic AI tools can generate reasonably looking
code and text has made it very difficult to productively maintain such
interactions with new contributors. If contributions of code are just put in
front of reviewers and discussions are only piped into an LLM, while the
“contributor” is doing little more than acting as a clipboard between the LLM
and the human developers, then the developers are better off just to interact
with the LLM themselves. In other words, spending our time on humans is often a
worthwhile effort, spending our time on interacting with an LLM while
maintaining respect and understanding for a human who does not seem to be
intellectually involved is not.


## The issue of trust

The question of trust emerged as the key problem: The developers of the project
trust each other to use AI responsibly. We know that **we understand and own the
code that we are contributing** and that **we are responsible for our
contribution**, no matter how it was created.  We trust each other to "do our
homework" and check our own contributions to lighten everybody else's load. We
do not overwhelm each other with demands. We trust that we are all endeavoring
to be good stewards of our code bases and that we share common values to
further the project.

New contributors have not earned this level of trust. We do not know their
motivation for contributing code and if it will be worth our time engaging more
deeply. 

In the past, that was not a problem: a new contribution (such as code or docs)
in itself could be immediately valuable. Writing a lot of code was not easy and
hence there was a manageable amount of contributions to review. The workload
balance was typically heavier on the contributor than on the reviewer side. But
now that code can be quickly generated, the balance has shifted completely, and
traditional contribution review has become untenable. 

As a project we have made the choice to **have human developers be the stewards
of the project** and we therefore do not intend to outsource code review solely to AI
models, which some might suggest as a solution to keep pace with contributions. Even so, our goal
would not be to try and incorporate all new code. We have been judicious in the
past to not take on too much technical debt and we will continue to do so and keep
the code base human-maintainable.

In short, in order to decide if we want to dedicate time to interacting with a
new contribution, we will often use trust as a shortcut to evaluate the
likelihood that we will spend our time well and further the goals of the
project.

We recognize that the traditional "easy PR" for a trivial problem has become
less useful as a way for new contributors to gain and build trust---it's easier
for the developers to tell an LLM to solve the issue than to review someone
else's LLM-based contribution. Solving "hard issues" is also not
straightforward---if a problem is complicated, then a solution is likely also
complicated and multifaceted, and requires specific expertise. If this expertise is not visible,
then again it's easier for a developer to work on the problem by themselves.



## Handling contributions

New contributors need to understand that they will no longer be judged by the
code that they contribute.

Instead, relevant expertise, relevant discussions, broader engagement across
the project, interactions at meetings, ... will make new contributors stand
out.

We will **reject PRs more frequently** than we have in the past. Based on
experience, contributions that have demonstrated real-world relevance tend to
get the attention of the development team. Unsolicited new features or
potential issues discovered by fuzzers or LLM-driven approaches without
immediate demonstrated problems for typical use cases may not get reviewed and
eventually closed. Similarly, lack of meaningful interaction and responses will
lead to PR/issue closures.

We have also **introduced limits to the number of open PRs for new
contributors**; currently we allow one open PR for contributors that do not
have at least two merged PRs in the repository or have been granted write
access. We hope that this helps shift the focus to contributions with higher
quality interactions. We will review this policy periodically.


## Further Reading

We found the following articles useful while considering our policy and how we want to use AI tools in our project:

* UK Institute for Research Software: [New guide: Responsible Use of AI in
  Research
  Software](https://www.software.ac.uk/news/new-guide-responsible-use-ai-research-software)
* Ten simple rules for AI-assisted Coding in Science [arXiv:2510.22254](https://arxiv.org/abs/2510.22254)
* [Better Code, Better Science](https://bettercode-book.org/) , Russel A
  Poldrack (see Chapter 5 [Coding with
  AI](https://bettercode-book.org/book-ai-coding-assistants.html) )


## Last words

We know that many other projects have similar discussions as we have in MDAnalysis.
The landscape is changing rapidly and we will adapt, including periodic reviews of our policies and approaches.
In all of these changes, we will always keep in mind that MDAnalysis is not just software but really a community.
And we intend to keep fostering this community.

— MDAnalysis [Core Developers][@MDAnalysis/coredevs]



[AI Policy 2.0]: https://github.com/MDAnalysis/mdanalysis/blob/3ec0c1190db0ba2addca87a269b1fafeb2dae123/AI_POLICY.md
[MDAnalysis organization]: https://github.com/MDAnalysis/
[mission]: {{ site.baseurl }}/pages/mission
[funding]: {{ site.baseurl }}/pages/funding
[GSoC]: {{ site.baseurl }}/pages/funding/#google
[team]: {{ site.baseurl }}/team
[@mdanalysis/coredevs]: {{ site.baseurl }}/pages/governance/#mdanalysis-core-developers
