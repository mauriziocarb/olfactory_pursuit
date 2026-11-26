#OPTIONS
WHICH = #fixed_
FLAGS =  -DMDP -DMOVINGSOURCE -Dperiodic_BC  #-Dreflective_BC  -DPRINTBELIEF #-DHITS_FROM_FILE #-DGEN_HITS -DIC_FROM_FILE

#COMPILER
CC = g++
#CFLAGS  = -fsanitize=address  -Wall -O0 -g #debug
CFLAGS  = -O3 -std=c++11
CFLAGS += -lgsl -lgslcblas -lm #-static
# -I/opt/homebrew/include -L/opt/homebrew/lib 
#-I/opt/local/include  -L/opt/local/lib -lgsl -lgslcblas -lm

#FILES
INCLUDES =

default: search post

search: ../${WHICH}src/main.cc
	${CC} -o ${WHICH}multiagent_search ../${WHICH}src/main.cc ${CFLAGS} ${INCLUDES} ${FLAGS}

clean:
	rm -rf *.o 
	@echo "Cleaned."

post:
	@echo "compiled"
	@echo "output is: ${WHICH}multiagent_search"

