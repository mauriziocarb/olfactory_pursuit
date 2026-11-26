#OPTIONS
WHICH = #fixed_
FLAGS = -DMDP -DMOVINGSOURCE -Dperiodic_BC #-DDIAG -DPRINTBELIEF # -Dreflective_BC #-DENTROT # #-DHITS_FROM_FILE #-DGEN_HITS  # ##-DPRINTLK -DPRINTCONC  -DIC_FROM_FILE

#COMPILER
CC = g++
CFLAGS  =     -O3 -std=c++11 #DEBUG -fsanitize=address  -Wall -O0 -g   #
CFLAGS += -lgsl -lgslcblas -lm -static
# -I/opt/homebrew/include -L/opt/homebrew/lib 
#-I/opt/local/include  -L/opt/local/lib -lgsl -lgslcblas -lm

#FILES
INCLUDES =

default: search post

search: ../${WHICH}src/main.cc
	${CC} -o ${WHICH}multiagent_search_l ../${WHICH}src/main.cc ${CFLAGS} ${INCLUDES} ${FLAGS}

clean:
	rm -rf *.o 
	@echo "Cleaned."

post:
	@echo "compiled"
	@echo "output is: ${WHICH}multiagent_search"

