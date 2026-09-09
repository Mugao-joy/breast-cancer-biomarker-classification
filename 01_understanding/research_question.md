# Can a small set of biologically meaningful gene-expression biomarkers distinguish molecular subtypes of breast cancer?

## Research Question

> **Can a small set of biologically meaningful gene-expression biomarkers distinguish molecular subtypes of breast cancer?**

The idea behind this question is:

```text
Breast cancer
      ↓
contains different kinds of tumours
      ↓
tumours have different molecular characteristics
      ↓
some of these differences are reflected in gene expression
      ↓
certain genes can act as biomarkers
      ↓
a small group of meaningful biomarkers may contain enough information
to distinguish molecular subtypes
```

In other words:

> **Can we capture some of the biological differences between breast-cancer subtypes using only a relatively small number of meaningful genes?**

---

# 1. What is breast cancer?

Breast cancer isn't one single disease.

It is a group of cancers that arise from cells in the breast and begin growing abnormally.

Normally, cells:

* receive signals telling them when to grow
* divide when necessary
* perform their specialized functions
* stop dividing when appropriate
* eventually undergo controlled cell death when damaged or no longer needed

Cancer develops when cells acquire changes that allow them to grow and survive abnormally.

One important thing to understand is:

> **Two people can both have "breast cancer" while their tumours can be biologically quite different.**

This is one of the reasons classification becomes important.

---

# 2. What is a tumour?

A tumour is an abnormal mass of cells produced when cells grow and divide excessively or fail to die normally.

A tumour can be:

* **Benign** — does not behave like cancer and does not invade nearby tissues in the same way.
* **Malignant** — cancerous and capable of invading surrounding tissue and potentially spreading.

For this project, I am interested in **malignant breast tumours**.

At the molecular level, a tumour is a population of cells with a particular biological state.

Those cells may have different:

* mutations
* proteins
* receptors
* signalling pathways
* metabolic behaviour
* patterns of gene expression

So when we analyse a tumour's molecular data, we are essentially trying to understand:

> **What is this tumour biologically?**

---

# 3. What is gene expression?

A gene contains information used by a cell to produce a functional product, often a protein.

However, having a gene does not necessarily mean that the gene is actively being used.

**Gene expression** describes, broadly, how actively a gene is being transcribed and used by a cell.

If a gene is highly expressed, we may detect a relatively large amount of its RNA.

If it is expressed at a low level, we detect less.

A simplified view is:

```text
DNA
 ↓
RNA
 ↓
Protein
 ↓
Cell behaviour
```

Therefore, gene-expression data can give us something like a **molecular activity profile of a tumour**.

---

# 4. What is a biomarker?

A **biomarker** is a measurable biological characteristic that provides information about a biological or disease-related state.

Examples can include:

* a gene
* a gene-expression level
* a protein
* a mutation
* a metabolite
* a hormone/receptor
* a physiological measurement

For this project, I am particularly interested in **gene-expression biomarkers**.

In this context, I can think of them as:

> **Genes whose expression levels provide useful information about the biological state we are studying.**

For example, imagine we discover that:

| Gene   | Luminal A | Luminal B | HER2-enriched | Basal-like |
| ------ | --------: | --------: | ------------: | ---------: |
| Gene X |      High |      High |           Low |        Low |

Gene X could potentially contain information useful for distinguishing those groups.

But one gene probably isn't enough.

We might instead have:

```text
Gene X → hormone signalling
Gene Y → proliferation
Gene Z → HER2 signalling
Gene A → basal-cell characteristics
```

Together, these genes may give us a much richer picture of the tumour.

This is why I am interested in a **small set of biologically meaningful biomarkers**, rather than simply using thousands of genes without considering what they mean biologically.

---

# 5. What are ER, PR and HER2?

These are particularly important because they help us understand the biology behind breast-cancer classification.

## ER — Estrogen Receptor

ER is a receptor/protein that can respond to the hormone **estrogen**.

Some breast-cancer cells have substantial ER activity.

These cancers are generally referred to as:

> **ER-positive**

This tells us something important about the tumour's biology:

> **Estrogen signalling is relevant to the tumour.**

---

## PR — Progesterone Receptor

PR is the **progesterone receptor**.

Like ER, its presence provides information about hormone-related signalling in the tumour.

For example, a tumour can be:

```text
ER positive
PR positive
```

This suggests that the tumour is strongly associated with hormone-receptor signalling.

---

## HER2

HER2 stands for **human epidermal growth factor receptor 2**.

It is a receptor involved in signalling pathways that can promote:

* cell growth
* cell division
* survival

Some breast cancers have abnormally high HER2 activity, often associated with increased HER2 protein expression and/or HER2 gene amplification.

These are called:

> **HER2-positive breast cancers**

HER2 therefore tells us something about the biological signalling that may be important in the tumour, and HER2 status can influence treatment decisions.

---

# 6. What is receptor status?

When clinicians talk about breast-cancer **receptor status**, they are essentially asking questions such as:

```text
Is the tumour ER positive?
Is the tumour PR positive?
Is the tumour HER2 positive?
```

For example:

| Tumour | ER | PR | HER2 |
| ------ | -- | -- | ---- |
| A      | +  | +  | −    |
| B      | +  | −  | −    |
| C      | −  | −  | +    |
| D      | −  | −  | −    |

These patterns already tell us that the tumours are not biologically identical.

This leads naturally to the idea of **molecular subtypes**.

---

# 7. What does "molecular subtype" mean?

A **molecular subtype** is a group of tumours that share a characteristic molecular pattern.

we can ask:

> **"What kind of breast cancer is this at the molecular level?"**

Breast tumours can have substantially different patterns of gene activity.

For example:

* one tumour might strongly express genes associated with hormone signalling
* another might have strong proliferation-related activity
* another might show HER2-related biology
* another might show basal-like gene-expression patterns

Therefore, I can think of molecular subtypes as:

> **Biologically distinct patterns within the larger disease category of breast cancer.**

---

# 8. The four molecular subtypes I am interested in

For this project, I want to understand four major groups:

* Luminal A
* Luminal B
* HER2-enriched
* Basal-like

A useful simplified mental model is below.

---

## Luminal A

### Mental model

> **Hormone-related + generally lower proliferation**

These tumours tend to have strong hormone-receptor-related biology, particularly ER-related signalling, and relatively lower proliferation compared with Luminal B.

A simplified picture:

```text
ER biology       ↑↑↑
PR biology       ↑
HER2 biology     ↓
Proliferation    ↓
```

---

## Luminal B

### Mental model

> **Hormone-related + more proliferation**

Luminal B tumours are still broadly luminal/hormone-related, but are generally more proliferative and/or biologically aggressive than Luminal A.

A simplified picture:

```text
ER biology       ↑↑
PR biology       variable
HER2 biology     variable
Proliferation    ↑↑
```

An important point is:

> **Luminal A and Luminal B are not simply "ER positive vs ER negative".**

There are more biological dimensions involved.

---

## HER2-enriched

> **Strong HER2-related molecular signalling**

These tumours show a molecular programme associated with HER2 signalling.

A simplified picture:

```text
Hormone biology       variable
HER2-related biology  ↑↑↑
Proliferation         ↑
```

An important distinction:

> **HER2-enriched is a molecular subtype, while HER2-positive is a clinical/pathological receptor-status category.**

They are related, but they are **not interchangeable terms**.

This distinction will matter later when choosing the dataset and defining our classification labels.

---

## Basal-like / Triple-negative

### Mental model

> **Different biology from the hormone-driven luminal tumours**

Basal-like tumours show gene-expression patterns associated with basal/myoepithelial characteristics.

Clinically, many basal-like cancers are **triple-negative**, meaning:

```text
ER −
PR −
HER2 −
```

However:

> **Basal-like ≠ exactly the same thing as triple-negative.**

They overlap substantially, but they are defined differently.

This is another distinction that I will need to be careful about when eventually choosing the dataset and defining the labels.

---

# 9. Why do these tumours behave differently?

Imagine two tumours.

### Tumour A

Its cells depend heavily on hormone-related signalling:

```text
Estrogen
   ↓
ER
   ↓
Gene activation
   ↓
Cell growth / survival
```

### Tumour B

Its biology is dominated by another signalling programme:

```text
HER2-related signalling
        ↓
Growth pathways
        ↓
Cell proliferation
```

### Tumour C

It does not have strong hormone-receptor signalling or HER2 signalling and instead has a different molecular programme.

The underlying molecular machinery is different.

Because molecular machinery influences cell behaviour, tumours can differ in:

* growth rate
* aggressiveness
* metastatic potential
* prognosis
* response to treatment

Therefore:

> **Classification isn't simply putting tumours into arbitrary boxes.**

We are trying to identify **biologically meaningful patterns**.

---

# 10. Why does classification matter clinically?

Suppose two patients both receive the diagnosis:

> **Breast cancer**

That diagnosis alone does not tell a doctor everything they need to know about the tumour.

The tumour's molecular characteristics can influence:

* prognosis
* treatment selection
* expected response to therapy
* disease monitoring
* research into targeted treatments

For example, if a tumour depends on a particular biological pathway, that pathway may represent a potential therapeutic target.

Therefore, classification helps us move from:

> **"Does this person have breast cancer?"**

towards:

> **"What kind of breast cancer is this biologically, and what does that tell us?"**

---

# 11. Why might gene expression distinguish these subtypes?

This is the fundamental biological reasoning behind my research question.

Different molecular subtypes have different biological programmes.

Different biological programmes involve different cellular processes.

Different cellular processes result in different patterns of gene activity.

Therefore:

```text
Different biology
       ↓
Different cellular processes
       ↓
Different gene activity
       ↓
Different gene-expression patterns
       ↓
Potentially distinguishable subtypes
```

This gives us the basic hypothesis behind the project:

> **If molecular subtypes have biologically different patterns of gene activity, then gene-expression measurements may contain information that allows us to distinguish those subtypes.**

---

# 12. Why focus on a small set of biomarkers?

Imagine we measure the expression of 20,000 genes in a tumour.

It may be possible that only a smaller number of genes capture much of the biological variation relevant to our classification problem.

For example:

```text
Gene A → hormone signalling
Gene B → proliferation
Gene C → HER2-related signalling
Gene D → basal-like biology
Gene E → cell-cycle activity
```

Rather than simply asking:

> "Can thousands of genes predict the subtype?"

I want to ask:

> **"Can a relatively small set of biologically meaningful genes distinguish the subtypes?"**

This introduces biological reasoning into the classification problem.

The goal is therefore not only to build a model that predicts a label, but also to understand **why the measurements might contain information about that label**.

---

# 13. The research questions

### Primary research question

> **Can a small set of biologically meaningful gene-expression biomarkers distinguish molecular subtypes of breast cancer?**

### Secondary research question

Once we establish whether the selected biomarkers contain useful information:

> **Can statistical and machine-learning methods improve classification based on these biomarkers?**

This gives the project a progression:

```text
BIOLOGICAL QUESTION
        ↓
Understand the disease and biomarkers
        ↓
Find an appropriate public dataset
        ↓
Understand what every measurement means
        ↓
Clean and preprocess the data
        ↓
Explore the biology statistically
        ↓
Select biomarkers based on scientific reasoning
        ↓
Build a baseline statistical classifier
        ↓
Try machine-learning models
        ↓
Evaluate honestly
        ↓
Interpret the biological meaning
        ↓
Discuss clinical limitations
```

---

# 14. What would it mean if the classifier performs well?

Suppose that later in the project we build a classifier and it achieves **95% accuracy** on an appropriately held-out test set.

An appropriate interpretation would be:

> **"Using this dataset, these selected gene-expression biomarkers, and this experimental setup, our model was able to correctly classify 95% of the samples into the defined molecular-subtype categories."**

A strong result could suggest that:

> **The selected biomarkers contain information associated with the molecular differences between the subtypes.**


It could suggest that the genes we selected are capturing differences related to processes such as:

* hormone signalling
* proliferation
* HER2-related pathways
* basal-like biology
* cell-cycle activity

---

# 15. What would a good classifier NOT mean?

A high classification accuracy would **not automatically mean**:

* the biomarkers cause the cancer
* the biomarkers are sufficient for clinical diagnosis
* the model will work in a hospital
* the model will work for every breast-cancer patient
* the model will perform equally well on another dataset
* the model can replace existing clinical testing
* the model has demonstrated clinical utility

Model performance can depend heavily on:

* dataset composition
* sample size
* class imbalance
* measurement technology
* preprocessing
* batch effects
* how the subtype labels were assigned
* feature selection
* train/test splitting
* data leakage
* whether the dataset represents the wider patient population

Therefore, one of the principles I want to maintain throughout this project is:

> **Good performance on a dataset is evidence about the model's performance in that experimental setting. It is not automatically evidence of clinical usefulness.**

---

# Current understanding

At this stage, my understanding is that breast cancer is not a single biologically uniform disease. Different tumours can have different molecular characteristics, including different receptor activity, signalling pathways and patterns of gene expression.

Molecular subtypes attempt to capture some of these biologically meaningful differences.

Because gene expression reflects which genes are more or less active in cells, it may contain information about the biological state of a tumour.

This leads to my research question:

> **Can a small set of biologically meaningful gene-expression biomarkers distinguish molecular subtypes of breast cancer?**

The next question is whether statistical and machine-learning methods can use that biological information to classify tumours accurately.

However, classification performance alone will not demonstrate that we have created a clinical diagnostic. The results must be interpreted within the limitations of the dataset, the biomarkers, the labels and the experimental design.
