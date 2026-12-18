.. module:: exports

The **exports** module
======================

CIViCpy supports exporting of CIViC records to Variant Call Format (VCF) files.
This enables downstream analyses such as integrating with `IGV`_, `VEP`_, and
other common bioinformatics tools. VCF exports are maintained via the :mod:`civic_vcf_writer`
and :mod:`civic_vcf_record` modules in the civicpy.exports namespace::

    >>>from civicpy.exports.civic_vcf_writer import CivicVcfWriter
    >>>from civicpy.exports.civic_vcf_record import CivicVcfRecord

CIViCpy can also export CIViC Assertions as Global Alliance for Genomics and
Health (GA4GH) Genomic Knowledge Standards (GKS) JSON. The
:mod:`civic_gks_record` module builds GKS records, while
:mod:`civic_gks_writer` writes them in two formats. **Native JSON** includes
the full objects in each record. A **GKM Bundle** stores shared objects once
and links to them with JSON Pointers.

See the `GKM Starter Kit <https://ga4gh.github.io/gkm-starter-kit/latest/data/>`_
for examples of both formats.

Import the writer and record classes for both formats::

    >>>from civicpy.exports.civic_gks_writer import CivicGksWriter
    >>>from civicpy.exports.civic_gks_record import CivicGksClinSigAssertion, CivicGksOncogenicAssertion

Other file formats are planned for future releases. Suggestions are welcome on our
`GitHub issues page <https://github.com/griffithlab/civicpy/issues>`_.

VCF
---

VCFs are written using the :class:`civicpy.exports.CivicVcfWriter` class, to
which you add :class:`civicpy.exports.CivicVcfRecord` by adding them during
initialization. :class:`civic.Variant` records can be converted to
:class:`civicpy.exports.CivicVcfRecord` records by passing in the variant
during initialization.

In order to verify whether a variant can be converted to a CivicVcfRecord object, the convenience method
``is_valid_for_vcf`` can be called on a :class:`civic.Variant` object.

Each CivicVcfRecord object passed to the CivicVcfWriter is written to the VCF file.
If two records share the same chromosome, start position, and
reference allele(s), they will not be combined into one VCF record but will instead be written
as separate VCF records. Additional CIViC data are added to the VCF as annotations to the
``CSQ`` (consequence) ``INFO`` field. All CIViC molecular profiles that the underlying variant is a part
are identified and the evidence items and assertions linked to these molecular profiles are added
to the CSQ field with one CSQ entry for each evidence item and/or assertion. Whether
a specific CSQ entry reflects an evidence item or an assertion is determined by the
``CIViC Entity Type`` CSQ field. By utilizing the CSQ field for annotations, the resulting VCF is compatible for
import into Google BigQuery (git.io/bigquery-variant-annotation).

The status of the Assertions and EvidenceItems added to the CSQ annotations can
be controlled by the ``include_status`` parameter. Only items matching the
desired include_status(es) will be added to the CSQ annotation.

.. rubric:: VCF CSQ Field Attributes
.. list-table::
   :widths: 20 70 10
   :header-rows: 1

   * - CSQ Field
     - Description
     - Compound Field [*]_
   * - Allele
     - Alternate allele
     - No
   * - Consequence
     - CIViC sequence ontology variant types for this variant
     - Yes
   * - SYMBOL
     - HGNC gene symbol for the gene associated with this variant
     - No
   * - Entrez Gene ID
     - Entrez gene identifier for the gene associated with this variant
     - No
   * - Feature_type
     - "transcript"
     - No
   * - Feature
     - The Ensembl identifier for the CIViC representative transcripts of this variant
     - No
   * - HGVSc
     - Variant representation using HGVS notation (DNA level), corresponding to the Feature
     - No
   * - HGVSp
     - Variant representation using HGVS notation (Protein level), corresponding to the Feature
     - No
   * - CIViC Variant Name
     - The CIViC variant name of this variant
     - No
   * - CIViC Variant ID
     - The CIViC internal identifier for this variant
     - No
   * - CIViC Variant Aliases
     - CIViC aliases for this variant
     - Yes
   * - CIViC Variant URL
     - CIViC URL for this variant
     - No
   * - CIViC Molecular Profile Name
     - The CIViC molecular profile name for the molecular profile of the evidence item or assertion described in this CSQ record. The molecular profile may either be a simple molecular profile for just this variant or a complex molecular profile involving this variant in combination with other CIViC variants.
     - No
   * - CIViC Molecular Profile ID
     - The CIViC internal identifier for the molecular profile
     - No
   * - CIViC Molecular Profile Aliases
     - CIViC aliases for this molecular profile
     - Yes
   * - CIViC Molecular Profile URL
     - CIViC URL for this molecular profile
     - No
   * - CIViC HGVS
     - CIViC HGVS strings for this variant
     - Yes
   * - Allele Registry ID
     - The allele registry identifier for this variant
     - No
   * - ClinVar IDs
     - ClinVar IDs associated with this variant
     - Yes
   * - CIViC Molecular Profile Score
     - The CIViC score reflecting the reelative abundance of total available curated evidence for this molecular profile
     - No
   * - CIViC Entity Type
     - The type of entity being annotated, either "evidence" or "assertion"
     - No
   * - CIViC Entity ID
     - The CIViC internal identifier for the entity being annotated
     - No
   * - CIViC Entity URL
     - The CIViC direct URL to the entity being annotated
     - No
   * - CIViC Entity Source
     - For evidence entities, the identifier of the publication used to create the evidence including the source type in the format "sourceId_(sourceType)"
     - No
   * - CIViC Entity Variant Origin
     - The variant origin of the entity being annotated, either "Somatic", "Rare Germline", "Common Germline", "Unknown", "N/A", or "Mixed"
     - No
   * - CIViC Entity Status
     - The status of the CIViC entity being annotated, either "submitted", "accepted", or "rejected"
     - No
   * - CIViC Entity Significance
     - The type of signifiance of the entity being annotated
     - No
   * - CIViC Entity Direction
     - The direction of the significance of the entity being annotated, either "Supports", or "Does Not Support"
     - No
   * - CIViC Entity Disease
     - The cancer or cancer subtype context for the entity being annotated
     - No
   * - CIViC Entity Therapies
     - A list of therapies applicable to the entity being annotated
     - Yes
   * - CIViC Entity Therapy Interaction Type
     - A term describing now more than one therapy interact with each other in the context of the entity being annotated, either "Combination", "Sequential", or "Substitutes"
     - No
   * - CIViC Evidence Phenotypes
     - A list of HPO phenotype terms linked to entity being annotated
     - Yes
   * - CIViC Evidence Level
     - For evidence entities, a level describing the robustness of the of the study supporting the evidence
     - No
   * - CIViC Evidence Rating
     - For evidence entities, a 1-5 rating indicating the curator's confidence in the quality of the summarized evidence as a number of stars
     - No
   * - CIViC Assertion ACMG Codes
     - For assertion entities, a list of ACMG codes used in the assessment of the variant under the ACMG/AMP classification guidelines
     - Yes
   * - CIViC Assertion AMP Category
     - For assertion entities, a clinical classification by AMP/ASCO/CAP guidelines
     - No
   * - CIViC Assertion NCCN Guideline
     - For assertoin entities, a string of the NCCN guideline and version
     - No
   * - CIVIC Assertion Regulatory Approval
     - For assertion entities, a boolean indicating whether or not the therapies in this assertion have regulatory approval for the treatment of the assertion disease
     - No
   * - CIVIC Assertion FDA Companion Test
     - For assertion entities, a boolean indication whether or not theassertion has an associated FDA companion test
     - No

.. [*] Compound fields contain multiple values and use the ampersand (&) character to delineate values

CivicVcfRecord
~~~~~~~~~~~~~~

.. autoclass:: civicpy.exports.civic_vcf_record.CivicVcfRecord
   :members:

CivicVcfWriter
~~~~~~~~~~~~~~

.. autoclass:: civicpy.exports.civic_vcf_writer.CivicVcfWriter
   :members:

Example
~~~~~~~

Here's an example of how to export all variants from CIViC to VCF::

	from civicpy import civic
    from civicpy.exports.civic_vcf_writer import CivicVcfWriter
    from civicpy.exports.civic_vcf_record import CivicVcfRecord

    records = []
    for variant in civic.get_all_variants():
        if variant.is_valid_for_vcf():
            records.append(CivicVcfRecord(variant))
    CivicVcfWriter("civic_variants.vcf", records)

.. _`IGV`: https://software.broadinstitute.org/software/igv/
.. _`VEP`: https://useast.ensembl.org/info/docs/tools/vep/index.html

GKS JSON
--------

VRS, Cat-VRS, and VA-Spec are part of the Genomic Knowledge Model (GKM),
developed by the GA4GH Genomic Knowledge Standards (GKS) work stream.

CIViCpy converts CIViC Assertions and their supporting Evidence into GKS
Statements. A Statement describes the evidence and provenance for a claim,
while its Proposition describes the claim itself. Related concepts include
molecular profiles, diseases, phenotypes, and therapies.

Exporting Assertions
~~~~~~~~~~~~~~~~~~~~

.. important::

   GKS JSON export uses the `VICC Variation Normalizer
   <https://github.com/cancervariants/variation-normalization/>`_ to build
   categorical variants. The CLI and default Python integration use its REST API,
   which requires a running service.

   The recommended setup is the `Docker installation
   <https://github.com/cancervariants/variation-normalization/#docker-installation-preferred>`_.
   By default, CIViCpy expects the service to be available at
   ``http://127.0.0.1:8000/variation``. To use a different endpoint, set the
   ``CIVICPY_VARIATION_NORMALIZER_URL`` environment variable.
   Python callers may instead pass a custom ``VariationNormalizerDataProxy`` backed
   by the VICC Variation Normalizer Python API.

ClinVar requires records submitted under the same assertion criteria to
share a submission type. Export one Native JSON file per submission type. Use
``clinical_impact`` for diagnostic, prognostic, and predictive Assertions
and ``oncogenicity`` for oncogenic Assertions::

    civicpy create-gks-json --organization-id 1 --submission-type clinical_impact -o civic-gks.json
    civicpy create-gks-json --organization-id 1 --submission-type oncogenicity -o civic-oncogenicity.json

Export accepted clinical significance and oncogenicity Assertions and their
accepted Approvals as a GKM Bundle. By default, the export includes Assertions
without Approvals and those that are not ready for ClinVar.
Add ``--organization-id`` to limit the export to one organization's Approvals
and the Assertions it approved::

    civicpy create-gkm-bundle -o civic-gkm-bundle.json

An export can succeed even if it skips some Assertions. Both formats list
their IDs in ``failedAssertionIds``. Native JSON also includes the reasons in
``errors``. If no Assertions qualify, the CLI logs a warning and writes no file.

In Python, pass :class:`civicpy.exports.civic_gks_record.CivicGksClinSigAssertion`
and :class:`civicpy.exports.civic_gks_record.CivicGksOncogenicAssertion` records
to :class:`civicpy.exports.civic_gks_writer.CivicGksWriter`. The writer uses
Native JSON by default. Pass ``bundle=True`` to write a GKM Bundle::

    from pathlib import Path

    CivicGksWriter(Path("civic-gks.json"), records)
    CivicGksWriter(Path("civic-gkm-bundle.json"), records, bundle=True)

To check whether an Assertion can be transformed into a
``CivicGksClinSigAssertion`` or ``CivicGksOncogenicAssertion``, call
``is_valid_for_gks_json`` on the :class:`civic.Assertion` object.

What's in a GKM Bundle
~~~~~~~~~~~~~~~~~~~~~~

A GKM Bundle organizes CIViC data into collections in a single JSON file.
When several Statements share a variant, gene, source, or proposition, the
bundle stores it once. Each Statement links to the same entry with a JSON
Pointer. For example, ``#/molecularProfile/civic.mpid:33`` points to
``bundle["molecularProfile"]["civic.mpid:33"]``.

Each Approval's contribution includes its organization's ClinVar accession
when available. The Statement uses ``clinvarAccession`` for one accession and
``clinvarAccessions`` for multiple distinct accessions.

CIViCpy keeps existing identifiers and generates stable identifiers for shared
objects that lack one, such as propositions and therapy groups.
If an identifier has conflicting representations, CIViCpy keeps the first
in Statement ID order and logs a warning.

In this example, Assertion ``civic.aid:6`` links to Evidence Item
``civic.eid:2997`` through ``hasEvidenceItems``. Each Statement's
``proposition`` links to the claim it makes::

    {
      "proposition": {
        "civic.proposition:-AKWXtNluL_XZYk5cDaaV7bKw6fKlPmD": {
          "id": "civic.proposition:-AKWXtNluL_XZYk5cDaaV7bKw6fKlPmD",
          "type": "VariantClinicalSignificanceProposition",
          "subject": "#/molecularProfile/civic.mpid:33",
          "geneContextQualifier": "#/feature/civic.gid:19",
          "predicate": "hasClinicalSignificanceFor",
          "objectCondition": "#/disease/civic.did:8"
        },
        "civic.proposition:lzu38uLu_bvAPfb7Jo_ol8741OJaSdnu": {
          "id": "civic.proposition:lzu38uLu_bvAPfb7Jo_ol8741OJaSdnu",
          "type": "VariantTherapeuticResponseProposition",
          "subject": "#/molecularProfile/civic.mpid:33",
          "predicate": "predictsSensitivityTo",
          "object": "#/therapy/civic.tid:146"
        }
      },
      "assertion": {
        "civic.aid:6": {
          "id": "civic.aid:6",
          "type": "Statement",
          "proposition": "#/proposition/civic.proposition:-AKWXtNluL_XZYk5cDaaV7bKw6fKlPmD",
          "hasEvidenceLines": [
            {
              "type": "EvidenceLine",
              "hasEvidenceItems": ["#/evidence/civic.eid:2997"],
              "targetProposition": "#/proposition/civic.proposition:lzu38uLu_bvAPfb7Jo_ol8741OJaSdnu"
            }
          ]
        }
      },
      "evidence": {
        "civic.eid:2997": {
          "id": "civic.eid:2997",
          "type": "Statement",
          "proposition": "#/proposition/civic.proposition:lzu38uLu_bvAPfb7Jo_ol8741OJaSdnu"
        }
      }
    }

.. note::

   The GKM Bundle Format currently uses JSON Pointers in organization and
   proposition fields that VA-Spec does not type as ``iriReference``. Resolve
   these fields according to the GKM Bundle Format.

Each CIViC variant groups its protein, coding, and genomic representations.
If a variant cannot be represented in VRS, the bundle keeps its original
identifier and label under ``unsupported``.

The bundle format is experimental. Check ``metadata.bundleFormatVersion``
when reading a bundle.
``statistics.collections`` summarizes the contents of each collection.

For a description of each collection, generate the GKM Bundle JSON Schema::

    civicpy create-gkm-bundle-schema

CIViCpy saves ``civic-gkm-bundle-v<bundle-format-version>.schema.json``
in the current directory. Generating the schema requires neither a CIViC
query nor the Variation Normalizer. Validation may require network access
to resolve references to upstream schemas.

CivicGksClinSigAssertion
~~~~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: civicpy.exports.civic_gks_record.CivicGksClinSigAssertion
   :members:
   :show-inheritance:

CivicGksOncogenicAssertion
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: civicpy.exports.civic_gks_record.CivicGksOncogenicAssertion
   :members:
   :show-inheritance:

CivicGksWriter
~~~~~~~~~~~~~~

.. autoclass:: civicpy.exports.civic_gks_writer.CivicGksWriter
   :members:

Variation Normalization
~~~~~~~~~~~~~~~~~~~~~~~

CIViC simple molecular profiles can be normalized to GA4GH VRS Allele or Copy
Number Change objects using the `VICC Variation Normalizer`_.

By default, CIViCpy lazily creates one shared
``VariationNormalizerRESTDataProxy`` when normalization is first needed. It uses
``http://127.0.0.1:8000/variation`` by default. Set
``CIVICPY_VARIATION_NORMALIZER_URL`` before constructing the first GKS molecular
profile to use a different REST endpoint.

The backend can instead be configured to use a downstream Python implementation.
Subclass ``VariationNormalizerDataProxy``, implement ``normalize``, and configure
an instance before creating any GKS molecular profiles::

   from civicpy.exports.civic_gks_record import CivicGksMolecularProfile
   from civicpy.exports.variation_normalizer import VariationNormalizerDataProxy


   class PythonVariationNormalizer(VariationNormalizerDataProxy):
       def normalize(self, expr: str):
           return python_api_normalizer.normalize(expr)

   CivicGksMolecularProfile.configure_variation_normalizer(
       PythonVariationNormalizer()
   )

The configured backend is reused by all subsequently constructed
``CivicGksMolecularProfile`` instances. The base data proxy handles the shared
profile parsing and eligibility checks.

.. _VICC Variation Normalizer: https://github.com/cancervariants/variation-normalization/

VariationNormalizerDataProxy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autoclass:: civicpy.exports.variation_normalizer.VariationNormalizerDataProxy
   :members:

VariationNormalizerRESTDataProxy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autoclass:: civicpy.exports.variation_normalizer.VariationNormalizerRESTDataProxy
   :members:

Examples
~~~~~~~~

GKS records share a single variation normalizer data proxy. Set
``CIVICPY_VARIATION_NORMALIZER_URL`` before running these examples to use an endpoint
other than the default.

Here's an example of how to export all assertions to GKS JSON::

    from pathlib import Path

    from civicpy import civic
    from civicpy.exports.civic_gks_record import (
        CivicGksRecordError,
        create_gks_record_from_assertion,
    )
    from civicpy.exports.civic_gks_writer import CivicGksWriter

    records = []

    for assertion in civic.get_all_assertions():
        if assertion.is_valid_for_gks_json():
            try:
                gks_record = create_gks_record_from_assertion(
                    assertion,
                )
            except CivicGksRecordError:
                continue
            else:
                records.append(gks_record)

    CivicGksWriter(Path("gks.json"), records)

Here's an example of how to export all assertions approved by a specific organization that are
ready for submission to ClinVar.::

    from pathlib import Path

    from civicpy import civic
    from civicpy.exports.civic_gks_record import (
        CivicGksRecordError,
        create_gks_record_from_assertion,
    )
    from civicpy.exports.civic_gks_writer import CivicGksWriter

    records = []
    organization_id = 1

    for approval in civic.get_all_approvals_ready_for_clinvar_submission_for_org(organization_id):
        assertion = approval.assertion

        if assertion.is_valid_for_gks_json():
            try:
                gks_record = create_gks_record_from_assertion(
                    assertion,
                    approval=approval,
                )
            except CivicGksRecordError:
                continue
            else:
                records.append(gks_record)

    CivicGksWriter(Path("gks.json"), records)
