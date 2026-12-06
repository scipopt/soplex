LDFLAGS		+=	-lm
ARFLAGS		=	crs
ZLIB_FLAGS	=
ZLIB_LDFLAGS 	=	-lz
CXXFLAGS        +=      $(GCCWARN) -ffp-contract=off -fvisibility=hidden -fvisibility-inlines-hidden -std=c++14
