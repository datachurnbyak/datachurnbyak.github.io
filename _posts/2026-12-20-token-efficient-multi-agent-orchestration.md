---
# Draft made by the ak-blog skill from an ak-note.
lng_pair: "id_token-efficient-multi-agent-orchestration"
title: "Cutting token costs when running 20 Claude Code agents in parallel"
author: "Amrit Koirala"
category: "Tools & workflows"
tags: ["claude code", "multi agent", "token optimization", "orchestration"]
#img: ":<slug>/<file>.png"   # thumbnail; none found in the note
date: 2026-12-20 09:19:00 -0600
meta_modify_date: 2026-12-20 09:19:00 -0600
meta_description: "Where the tokens went when about 20 parallel Claude Code agents built a book, and ten rules for running the next batch cheaper."
---

<!-- outline-start -->When you run many Claude Code agents in parallel, most of the tokens don't go into writing. They go into agents reading text and looking at images, because every read is re-sent on every later step. This post shows where the tokens went in one real project and gives ten rules, plus a prompt skeleton, for running the next batch cheaper.<!-- outline-end -->

## Context

I used about 20 parallel Claude Code agents to build 32 chapters of a kids' coding book. Each agent wrote 2 chapters, with app screenshots, AI art and a PDF per chapter. Afterwards I went through the agent transcripts to see where the tokens actually went.

The key idea: once an agent reads something, it is re-sent with every later call in that run. So the true cost of a read is **its size × the number of steps left after it**. A big file read early in a long run is the most expensive thing an agent can do.

## What the measurements showed

I measured 11 chapter agents (2,201 model calls). Share is "re-read cost": tokens × the number of later calls that re-send them.

| What agents did | Share |
|---|---|
| Reading text: brief, curriculum, neighbor chapters, `cat`/`sed`/`grep` output, long command output saved to files | ~38% |
| Looking at images: page previews ~10%, own crops and checks ~8%, app screenshots ~8%, AI art ~1% | ~27% |
| Writing files: chapter HTML and code | ~14% |
| Running tools: screenshot tool, running Python, PDF build | ~13% |
| Driving Copilot in the browser | ~3% |

- **Cost per agent:** about 150k–350k tokens (as the system reported them). The priciest agent had the most steps: it made Scratch screenshots with its own script, and it waited on other chapters.
- **No separate OCR cost.** The model reads text inside an image as part of looking at it. Each image costs about (width × height) / 750 tokens, roughly 1,100 for a letter-size preview and up to about 1,600 for 1024².
- **Hidden cost:** reading back long command output that had been saved to files, 8k–16k tokens each time (about 115k tokens in total).
- **Avoidable rework:** an extra round of 3 art agents (about 0.6M tokens) was only needed because Copilot was signed out when the chapter agents ran.
- **Cost model:** re-sent cached input is much cheaper per token than new input, and the model's own output is the most expensive. So long runs and verbose writing both matter. Check current prices before estimating dollars.

## Ten rules for the orchestrator

These apply to any job with many parallel workers: book or content production, an app plus its content, and so on.

### 1. Preflight before spawning anything

- Check every external dependency once, yourself: servers up (`curl` each port), sign-ins valid (open the AI-art site and confirm it isn't on a login page), disk space, tools on PATH (`python3` with PIL, Chrome).
- If a dependency needs the human (a password, a sign-in), stop and ask *before* spawning. Agents must never type passwords; they wait or skip, and that wastes a whole run.
- Put long-lived servers in visible terminal tabs. Note their ports in the brief, and give each agent its own debug port (`9600 + pid % 300`) so parallel headless browsers don't collide.

### 2. Plan with the strong model, build with the cheap one, review with the strong one

| Role | Model | Job |
|---|---|---|
| Planner | strongest (Opus) | One run per batch: writes the shared plan or "bible" (names, code versions, numbers, story arc, who does what). |
| Builders | cheaper (Sonnet) | Mechanical work: write from the plan, run code, screenshots, art, PDF, fixes. |
| Reviewer | strongest (Opus) | Reads only the finished output (text plus 2–3 previews) against a fixed checklist and sends a fix list back to the builder. It does not fix things itself, so it stays small. |
| Checks | scripts, no model | Overflow, layout, tests, spelling scan, image whitening, link and reference checks. |

- Keep the strongest model for the parts that need judgment: teaching order, voice, cross-chapter consistency, "is this a real bug?". You can also let it write the hardest units.
- A vague "review this" is expensive and finds little. Give the reviewer a checklist built from real past mistakes (there's one [below](#a-reviewer-checklist-from-real-mistakes)), and ask it to report only real problems.

### 3. A shared plan beats parallel guessing

- When work units depend on each other (in my case, one project carried through 11 chapters), have *one* agent design and *run* the whole arc first: every code version, every transcript, every planted bug. The parallel builders then copy from it.
- Without that, agents either wait and poll each other (wasted steps) or invent conflicting details.
- Order the batches so dependencies come first. If parallel is unavoidable, a builder does its independent parts first, then checks the neighbor's files, with a time limit and a "stand alone" fallback.

### 4. Short, targeted briefs

- Keep one shared brief of hard rules (style, paths, tools, "never do X"), plus a per-unit slice of only that unit's plan.
- Never make every agent read a 1,700-line curriculum. Extract each unit's section into its prompt.
- Tell agents to look things up narrowly: `grep -n`, `sed -n 'a,bp'`, `head`. Never `cat` whole files, and never read back saved big outputs in full.
- Every rule learned the hard way goes into the brief right away (for example: "typing steps must match the editor's auto-indent"). Rewording 19 finished chapters later cost far more than one line in the brief would have.

### 5. Image economy

- Preview only the pages that changed, at reduced size. Use full size only to confirm a specific detail.
- Check by script first (overflow pixels, missing files, image size). Look by eye only when a script flags something, or for a final pass.
- Look at each generated art image once, check it against a short list (no text or misspellings, white background, matches the description), and move on.
- For browser checks, use text tools (`get_page_text`, `find`, `read_page`) instead of screenshots. If a screenshot is needed, use a tiny one (scale 0.1–0.4).

### 6. Make the tools do the work

- Turn every repeated manual sequence into a script with a dry-run mode. In my case: the screenshot tool, PDF build, overflow check, layout check, image whitening, and an art receiver that saves images without a save dialog.
- Scripts print one-line summaries (`PDF OK | pages: 13 | KB: 2700`), not logs.
- Make the scripts handle the known pitfalls once: shared browser storage between runs, port clashes, content cropped wrongly on long programs, pins covering text.

### 7. Ownership and safety rules for parallel agents

- Each agent owns explicit paths (`chNN/`, its PDF, its `specs/chNN.json`) and touches nothing else, so two agents never write the same file.
- Agents never commit, push or deploy. The orchestrator commits after checks, and deploys only when the human asks.
- Each agent creates its own browser tab and closes it when done.
- Agents report problems instead of working around them: "Copilot sign-in page, typed nothing, closed my tab."

### 8. A fixed report format keeps the orchestrator's context small

Ask every agent for a short report with exactly these parts:

- files produced (with page counts)
- what's missing
- changes to the shared plan (or "none")
- doubts and open questions

Nothing else. No retelling of the whole process, and no full file lists.

### 9. Batch size and limits

- About 2 units per agent and 5–6 agents at a time worked well. More agents mean more browser-tab and port clashes, and a bigger chance of all of them stopping at the same time.
- On a usage-limit stop, the agents' work is saved. Resume each one with a message ("limit has reset, continue from where you stopped") instead of spawning a new one; a new agent starts cold.
- Send follow-up fixes to the agent that already has the context, not a new one.

### 10. After every batch, run the same steps

1. Scripted checks (overflow and layout diff against a baseline, tests, spelling scan).
2. A cross-reference check: every "Chapter N" mention is compared with chapter N.
3. A reviewer pass with the checklist.
4. Fix rounds sent back to the same builders.
5. Commit.
6. Measure: a small script over the agent transcripts that counts tokens by tool and by file type. Feed the top cost back into the brief.

## A reviewer checklist from real mistakes

This is the checklist my reviewer used. Every line comes from a mistake that actually happened.

- Spelling and style standard applied (US spelling).
- Steps the reader follows match the real tool's behavior (the editor auto-indents; the Tab key indents a selection).
- Every cross-reference to another unit is correct, and nothing relies on ideas not yet taught.
- Every printed output comes from a real run, with seeds and inputs recorded.
- Planted mistakes (AI errors, playtest bugs) are labeled as intentional and stay hidden until the unit that reveals them.
- Facts in notes for adults are checked (for example, the Scratch parent-email age is under 16, not 13).
- Layout: no overflow, nothing covering text, phone layout ok, length near target.
- Shared names, numbers and wording match the shared plan exactly.

## An orchestrator prompt skeleton

Fill in the angle brackets for your own project:

```
You orchestrate <N> units of <project>. Root: <path>. Never deploy unless I say so; never type passwords.
0. Preflight: check <servers/ports>, <sign-ins>, <tools>. If anything needs me, ask first.
1. Planner (opus): write <shared plan file> for this batch; run and verify everything it specifies.
2. Builders (sonnet), 5-6 at a time, 2 units each: prompt = shared brief path + this unit's plan slice
   + owned paths + ports + "no commit/deploy" + fixed report format.
3. When all builders finish: run <check scripts>; reviewer (opus) per unit with <checklist>;
   send fix lists to the same builders; re-check; commit.
4. Measure token use from transcripts; add the top lesson to the brief.
Report to me: what's done, what failed, what needs my decision. Short.
```

## Takeaways

- A read costs its size times the steps left after it. Cut early, large reads first: short briefs, per-unit slices, `grep`/`sed -n` instead of `cat`.
- Images were over a quarter of the cost. Check by script first, preview only what changed, and keep screenshots small.
- Check sign-ins and servers before spawning. One signed-out website cost a whole extra round of agents.
- Use the strong model to plan and review against a checklist, and a cheaper model to build.
- Measure from the transcripts after each batch, and put the top lesson straight into the brief.
