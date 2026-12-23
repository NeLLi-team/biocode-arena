# Generated file, do not edit. Regenerate from the repository root with:
#   pixi run -e default gen-pydantic nbb/schema/leaderboard_policy.yaml > nbb/leaderboard_policy_model.py
# then put these three header lines back at the top.
from __future__ import annotations

import re
import sys
from datetime import (
    date,
    datetime,
    time
)
from decimal import Decimal
from enum import Enum
from typing import (
    Any,
    ClassVar,
    Literal,
    Optional,
    Union
)

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    RootModel,
    SerializationInfo,
    SerializerFunctionWrapHandler,
    field_validator,
    model_serializer
)


metamodel_version = "1.11.0"
version = "None"


class ConfiguredBaseModel(BaseModel):
    model_config = ConfigDict(
        serialize_by_alias = True,
        validate_by_name = True,
        validate_assignment = True,
        validate_default = True,
        extra = "forbid",
        arbitrary_types_allowed = True,
        use_enum_values = True,
        strict = False,
    )





class LinkMLMeta(RootModel):
    root: dict[str, Any] = {}
    model_config = ConfigDict(frozen=True)

    def __getattr__(self, key:str):
        return getattr(self.root, key)

    def __getitem__(self, key:str):
        return self.root[key]

    def __setitem__(self, key:str, value):
        self.root[key] = value

    def __contains__(self, key:str) -> bool:
        return key in self.root


linkml_meta = LinkMLMeta({'default_prefix': 'nbb',
     'default_range': 'string',
     'description': 'Benchmark tier and resource-class policy for BioCode Arena.',
     'id': 'https://nelli-bio-bench.newlineages.com/schema/leaderboard-policy',
     'imports': ['linkml:types'],
     'name': 'leaderboard_policy',
     'prefixes': {'linkml': {'prefix_prefix': 'linkml',
                             'prefix_reference': 'https://w3id.org/linkml/'},
                  'nbb': {'prefix_prefix': 'nbb',
                          'prefix_reference': 'https://nelli-bio-bench.newlineages.com/schema/'}},
     'source_file': 'nbb/schema/leaderboard_policy.yaml'} )


class LeaderboardPolicy(ConfiguredBaseModel):
    """
    The complete benchmark policy.
    """
    linkml_meta: ClassVar[LinkMLMeta] = LinkMLMeta({'from_schema': 'https://nelli-bio-bench.newlineages.com/schema/leaderboard-policy'})

    version: str = Field(default=..., description="""Policy version. Change it when the ranking rules change.""", json_schema_extra = { "linkml_meta": {'domain_of': ['LeaderboardPolicy']} })
    core_tiers: list[str] = Field(default=..., description="""Dataset tiers that count for ranking.""", min_length=1, json_schema_extra = { "linkml_meta": {'domain_of': ['LeaderboardPolicy']} })
    evaluation_settings: Optional[list[EvaluationSetting]] = Field(default=None, description="""Resource classes that new runs of a dataset must use.""", json_schema_extra = { "linkml_meta": {'domain_of': ['LeaderboardPolicy']} })


class EvaluationSetting(ConfiguredBaseModel):
    """
    The resource class that new runs of one benchmark dataset must use.
    """
    linkml_meta: ClassVar[LinkMLMeta] = LinkMLMeta({'from_schema': 'https://nelli-bio-bench.newlineages.com/schema/leaderboard-policy'})

    bench: str = Field(default=..., description="""Benchmark name.""", json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    dataset: str = Field(default=..., description="""Dataset id within the benchmark.""", json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    host: str = Field(default=..., description="""Host that runs the benchmark.""", json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    threads: int = Field(default=..., description="""Number of CPU threads.""", ge=1, json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    mem_gb: float = Field(default=..., description="""Memory in GiB. Must be above 0 (the loader rejects 0, because LinkML has no exclusive minimum).""", ge=0, json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    gpu: Optional[str] = Field(default=None, description="""GPU model. Absent means CPU only.""", json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    timeout_s: Optional[int] = Field(default=None, description="""Time limit in seconds.""", json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    sota_mem_gb: Optional[float] = Field(default=None, description="""Extended SOTA Tier 2 memory ceiling in GiB.""", ge=0, json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    sota_timeout_s: Optional[int] = Field(default=None, description="""Extended SOTA Tier 2 inference time ceiling in seconds.""", ge=1, json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    dori_sota_mem_gb: Optional[int] = Field(default=None, description="""Dori CPU Tier 2 memory ceiling in GiB.""", ge=1, json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    dori_sota_timeout_s: Optional[int] = Field(default=None, description="""Dori CPU Tier 2 inference time ceiling in seconds.""", ge=1, json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })
    note: Optional[str] = Field(default=None, description="""Free text.""", json_schema_extra = { "linkml_meta": {'domain_of': ['EvaluationSetting']} })


# Model rebuild
# see https://pydantic-docs.helpmanual.io/usage/models/#rebuilding-a-model
LeaderboardPolicy.model_rebuild()
EvaluationSetting.model_rebuild()
