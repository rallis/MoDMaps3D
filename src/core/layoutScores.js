// Written by pipeline/score_layouts.py: how well each layout follows the distance matrix.
export const LAYOUT_SCORES = {
    "maps": [
        {
            "tag": "vert",
            "title": "Vertebrata",
            "points": 4322
        },
        {
            "tag": "ima",
            "title": "Insects, mammals and amphibians",
            "points": 2171
        },
        {
            "tag": "mam",
            "title": "Mammalia",
            "points": 872
        },
        {
            "tag": "pri",
            "title": "Primates",
            "points": 148
        }
    ],
    "methods": [
        {
            "key": "default",
            "label": "Default (classical MDS)"
        },
        {
            "key": "tsne",
            "label": "t-SNE"
        },
        {
            "key": "smacof",
            "label": "SMACOF"
        },
        {
            "key": "umap",
            "label": "UMAP"
        },
        {
            "key": "pacmap",
            "label": "PaCMAP"
        },
        {
            "key": "sammon",
            "label": "Sammon"
        },
        {
            "key": "hyperbolic",
            "label": "Hyperbolic"
        }
    ],
    "scores": {
        "default": {
            "vert": {
                "kept": 0.254,
                "rank": 0.436,
                "stress": 0.459
            },
            "ima": {
                "kept": 0.28,
                "rank": 0.706,
                "stress": 0.453
            },
            "mam": {
                "kept": 0.431,
                "rank": 0.215,
                "stress": 0.49
            },
            "pri": {
                "kept": 0.483,
                "rank": 0.513,
                "stress": 0.404
            }
        },
        "tsne": {
            "vert": {
                "kept": 0.664,
                "rank": 0.362,
                "stress": 0.339
            },
            "ima": {
                "kept": 0.637,
                "rank": 0.517,
                "stress": 0.328
            },
            "mam": {
                "kept": 0.673,
                "rank": 0.444,
                "stress": 0.352
            },
            "pri": {
                "kept": 0.608,
                "rank": 0.581,
                "stress": 0.383
            }
        },
        "smacof": {
            "vert": {
                "kept": 0.251,
                "rank": 0.647,
                "stress": 0.317
            },
            "ima": {
                "kept": 0.277,
                "rank": 0.647,
                "stress": 0.304
            },
            "mam": {
                "kept": 0.437,
                "rank": 0.457,
                "stress": 0.315
            },
            "pri": {
                "kept": 0.584,
                "rank": 0.609,
                "stress": 0.291
            }
        },
        "umap": {
            "vert": {
                "kept": 0.587,
                "rank": 0.383,
                "stress": 0.374
            },
            "ima": {
                "kept": 0.595,
                "rank": 0.566,
                "stress": 0.417
            },
            "mam": {
                "kept": 0.708,
                "rank": 0.431,
                "stress": 0.445
            },
            "pri": {
                "kept": 0.796,
                "rank": 0.341,
                "stress": 0.447
            }
        },
        "pacmap": {
            "vert": {
                "kept": 0.499,
                "rank": 0.363,
                "stress": 0.36
            },
            "ima": {
                "kept": 0.516,
                "rank": 0.548,
                "stress": 0.364
            },
            "mam": {
                "kept": 0.622,
                "rank": 0.205,
                "stress": 0.419
            },
            "pri": {
                "kept": 0.707,
                "rank": 0.646,
                "stress": 0.391
            }
        },
        "sammon": {
            "vert": {
                "kept": 0.232,
                "rank": 0.661,
                "stress": 0.317
            },
            "ima": {
                "kept": 0.255,
                "rank": 0.637,
                "stress": 0.304
            },
            "mam": {
                "kept": 0.39,
                "rank": 0.49,
                "stress": 0.316
            },
            "pri": {
                "kept": 0.553,
                "rank": 0.602,
                "stress": 0.291
            }
        },
        "hyperbolic": {
            "vert": {
                "kept": 0.326,
                "rank": 0.671,
                "stress": 0.055
            },
            "ima": {
                "kept": 0.34,
                "rank": 0.828,
                "stress": 0.047
            },
            "mam": {
                "kept": 0.496,
                "rank": 0.553,
                "stress": 0.056
            },
            "pri": {
                "kept": 0.601,
                "rank": 0.719,
                "stress": 0.044
            }
        }
    }
};
