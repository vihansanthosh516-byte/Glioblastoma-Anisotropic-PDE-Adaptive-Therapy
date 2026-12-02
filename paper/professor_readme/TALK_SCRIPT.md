# Talk Script: Meeting with Dr. Rockne (about 10 minutes)

Keep the GitHub page open. Scroll down as you talk. Say the **bold** lines nearly as written. The rest is a guide.

---

## 0. Opening (30 s)

**"Thank you for meeting with me. Last time I did not have a clear question. Now I have one, a locked plan, and results. Some of them are negative, and I want to show you those too."**

## 1. The question (1 min) · *show: Overview*

**"My question: can imperfect gene and MRI signals choose better glioblastoma treatment schedules, and how much should a schedule trust them?"**

- Point at the project map table: 3 tracks plus one integration step.
- **"Tracks A and B test whether the signals are real. Track C simulates schedules. EARF puts them together."**

## 2. How I test (30 s) · *show: section 2*

**"For every real-data test, I lock the plan and pass rule before I see the outcome. I run it once and keep failures."**

## 3. Main finding (1 min) · *show: Figure 1*

**"The main finding so far: the signals are weak."**

- Panel A: the core vs. edge effect goes away after adjusting for hypoxia.
- Panel B: my forecaster did not beat "no change" on 181 patients.
- Panel C: the MRI-biology link fell from 0.61 to 0.11 on untouched data.

**"That is why I built EARF: a controller should not lean on signals the evidence does not support."**

## 4. Track A (1 min) · *show: Track A table + chart*

- 4 tests: 3 failed, 1 inconclusive.
- **"The lesson I learned: random splits inflated accuracy from 0.64 to 0.79, so now I always hold out whole patients."**

## 5. Track B (2 min) · *show: Figure 2, then the table*

**"This is my anisotropic PDE. Same seed, same growth rate. Only the diffusion changes."**

- Round on the left, stretched along the fibers on the right. The volume stays about 6 mL.
- **"DTI changes where the tumor goes, not how big it gets."**
- **"In volume-only fits, D hit a bound in 147 of 154 patients. So D is not identifiable from volume. This is my first question for you."**

## 6. Track C (2 min) · *show: Figure 3, then Figure 4*

**"This is one virtual patient under three schedules."**

- Top: treat every cycle. Resistant cells (red) take over by day 359.
- Middle: an on/off rule on raw scans stops too early. Progression at day 127.
- Bottom: the filtered rule takes a break, then resumes. Progression at day 379.

**"Across 200 virtual patients, the filtered rule was no different from treating every cycle, but used about 6% fewer courses. Filtering the noise mattered."**

- Say it clearly: **"These kill and resistance rates are assumed. This is my second question."**

## 7. EARF (1 min) · *show: section 6*

**"EARF uses the same worst-case controller, but its trust range comes from my measured numbers. It is locked but has not run yet. It needs about 9,500 core-hours on the Tufts cluster."**

## 8. Limits (30 s) · *show: section 7*

**"To be honest about the limits: Track C and EARF are simulations, the tracks use different patients, and my real-data tests are small."**

## 9. Questions (2 min) · *show: section 9*

Ask all three, then **stop and listen.** Take notes.

1. What imaging makes D and ρ identifiable?
2. How should I anchor TMZ kill and resistance rates?
3. Is there a small question I could test on your data, or a supervised program I could join?

## 10. Close (15 s)

**"Thank you. I will send you this link and update it with what you suggest."**

---

### If he asks…

| Question | Short answer |
|---|---|
| "Why so many failures?" | "I lock the rule first, so I report what really happens. A fail means not confirmed, not disproved." |
| "Is EARF circular?" | "Partly. The worlds and the trust use the same numbers. A fixed strong-signal run checks this." |
| "Is the DTI realistic?" | "No. That tensor has FA ~0.87, higher than real brain. Figure 2 shows how the solver behaves, not the anatomy." |
| "What do you need?" | "Help anchoring the drug rates, and imaging that makes D identifiable." |
