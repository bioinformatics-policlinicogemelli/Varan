#Copyright 2025 bioinformatics-policlinicogemelli

#Licensed under the Apache License, Version 2.0 (the "License");
#you may not use this file except in compliance with the License.
#You may obtain a copy of the License at

#    http://www.apache.org/licenses/LICENSE-2.0

#Unless required by applicable law or agreed to in writing, software
#distributed under the License is distributed on an "AS IS" BASIS,
#WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#See the License for the specific language governing permissions and
#limitations under the License.

"""Column types that keep sample and patient identifiers as text.

pandas infers the type of every column it reads: an identifier made only
of digits (e.g. 2026000001, or 00012345 with its leading zeros) becomes a
number. It then no longer matches the same identifier read as text
elsewhere (file names, VCF headers, files read with dtype=str), loses its
leading zeros, and breaks string operations on it. Passing ID_DTYPES as
`dtype` to every read of a table holding identifiers keeps them as text,
while every other column is still inferred as before; columns a table does
not have are ignored.
"""

ID_COLUMNS = (
    "SAMPLE_ID", "PATIENT_ID", "SampleID", "PatientID",
    "Tumor_Sample_Barcode", "Matched_Norm_Sample_Barcode", "Sample_Id", "ID",
)

ID_DTYPES = dict.fromkeys(ID_COLUMNS, str)
