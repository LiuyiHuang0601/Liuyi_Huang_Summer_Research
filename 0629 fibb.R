fibb<- function(a,b){
  s<-c(1,1)
  for(i in 3:b) s[i]<-s[i-1]+s[i-2]
  return(s[(a-1):(b-1)])
}
