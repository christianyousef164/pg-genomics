# PostgreSQL's standard C extension build system (PGXS).
EXTENSION = genomics
MODULES = genomics
DATA = genomics--0.1.sql
PG_CONFIG = pg_config
PGXS := $(shell $(PG_CONFIG) --pgxs)
include $(PGXS)
